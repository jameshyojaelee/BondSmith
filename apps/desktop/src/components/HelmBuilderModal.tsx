import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import { formatChemTypography } from "./MarkdownChem";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

export type HelmBuilderMode = "peptide" | "dna" | "rna" | "modified_oligo";

export interface HelmEsiIon {
  readonly label: string;
  readonly polarity: "positive" | "negative";
  readonly charge: number;
  readonly monoisotopicMz: number;
  readonly averageMz: number;
}

export interface ParsedBiopolymerMonomer {
  readonly code: string;
  readonly helmSymbol: string;
  readonly displayLabel: string;
  readonly kind: "amino_acid" | "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna";
  readonly linkageAfter?: "peptide" | "po" | "ps";
}

export interface HelmAnalysisResult {
  readonly ok: boolean;
  readonly error?: string;
  readonly mode: HelmBuilderMode;
  readonly cyclic: boolean;
  readonly nCap: string;
  readonly cCap: string;
  readonly monomers: readonly ParsedBiopolymerMonomer[];
  readonly helm: string;
  readonly canonicalSequence: string;
  readonly formulaAscii: string;
  readonly formulaFormatted: string;
  readonly monoisotopicMw: number;
  readonly averageMw: number;
  readonly esiIons: readonly HelmEsiIon[];
}

export interface HelmBuilderInsertPayload extends HelmAnalysisResult {
  readonly rawInput: string;
}

export interface HelmBuilderModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly initialMode?: HelmBuilderMode;
  readonly initialSequence?: string;
  readonly initialCyclic?: boolean;
  readonly onInsert?: (payload: HelmBuilderInsertPayload) => void | boolean | Promise<void | boolean>;
}

type ElementSymbol = "C" | "H" | "N" | "O" | "S" | "P" | "F";
type ElementCounts = Record<ElementSymbol, number>;

const ELEMENTS_ORDER: readonly ElementSymbol[] = ["C", "H", "F", "N", "O", "P", "S"];

// CODATA / NIST monoisotopic atomic masses (Da)
const MONO_MASS: Readonly<Record<ElementSymbol, number>> = {
  C: 12.0,
  H: 1.00782503223,
  N: 14.00307400443,
  O: 15.99491461957,
  S: 31.9720711744,
  P: 30.97376199842,
  F: 18.99840316273,
};

// IUPAC 2021 standard atomic weights (Da)
const AVG_MASS: Readonly<Record<ElementSymbol, number>> = {
  C: 12.011,
  H: 1.008,
  N: 14.007,
  O: 15.999,
  S: 32.06,
  P: 30.973761998,
  F: 18.998403163,
};

const PROTON_MASS = 1.007276466621;

function emptyCounts(): ElementCounts {
  return { C: 0, H: 0, N: 0, O: 0, S: 0, P: 0, F: 0 };
}

function addCounts(target: ElementCounts, delta: Partial<ElementCounts>, mult = 1): void {
  for (const el of ELEMENTS_ORDER) {
    const v = delta[el];
    if (v) target[el] += v * mult;
  }
}

function computeMasses(counts: ElementCounts): { readonly mono: number; readonly avg: number } {
  let mono = 0;
  let avg = 0;
  for (const el of ELEMENTS_ORDER) {
    const n = counts[el];
    if (n !== 0) {
      mono += n * MONO_MASS[el];
      avg += n * AVG_MASS[el];
    }
  }
  return { mono, avg };
}

function formatHillFormula(counts: ElementCounts): string {
  const order: readonly ElementSymbol[] = counts.C > 0
    ? ["C", "H", "F", "N", "O", "P", "S"]
    : ["F", "H", "N", "O", "P", "S"];
  let out = "";
  for (const el of order) {
    const n = counts[el];
    if (n > 0) {
      out += n === 1 ? el : `${el}${n}`;
    }
  }
  return out;
}

// Neutral internal peptide residue formulas (-NH-CH(R)-CO-), matching crates/chem-model/src/helm.rs
const AMINO_ACID_RESIDUES: Readonly<Record<string, { readonly name: string; readonly formula: Partial<ElementCounts> }>> = {
  A: { name: "Ala", formula: { C: 3, H: 5, N: 1, O: 1 } },
  R: { name: "Arg", formula: { C: 6, H: 12, N: 4, O: 1 } },
  N: { name: "Asn", formula: { C: 4, H: 6, N: 2, O: 2 } },
  D: { name: "Asp", formula: { C: 4, H: 5, N: 1, O: 3 } },
  C: { name: "Cys", formula: { C: 3, H: 5, N: 1, O: 1, S: 1 } },
  E: { name: "Glu", formula: { C: 5, H: 7, N: 1, O: 3 } },
  Q: { name: "Gln", formula: { C: 5, H: 8, N: 2, O: 2 } },
  G: { name: "Gly", formula: { C: 2, H: 3, N: 1, O: 1 } },
  H: { name: "His", formula: { C: 6, H: 7, N: 3, O: 1 } },
  I: { name: "Ile", formula: { C: 6, H: 11, N: 1, O: 1 } },
  L: { name: "Leu", formula: { C: 6, H: 11, N: 1, O: 1 } },
  K: { name: "Lys", formula: { C: 6, H: 12, N: 2, O: 1 } },
  M: { name: "Met", formula: { C: 5, H: 9, N: 1, O: 1, S: 1 } },
  F: { name: "Phe", formula: { C: 9, H: 9, N: 1, O: 1 } },
  P: { name: "Pro", formula: { C: 5, H: 7, N: 1, O: 1 } },
  S: { name: "Ser", formula: { C: 3, H: 5, N: 1, O: 2 } },
  T: { name: "Thr", formula: { C: 4, H: 7, N: 1, O: 2 } },
  W: { name: "Trp", formula: { C: 11, H: 10, N: 2, O: 1 } },
  Y: { name: "Tyr", formula: { C: 9, H: 9, N: 1, O: 2 } },
  V: { name: "Val", formula: { C: 5, H: 9, N: 1, O: 1 } },
};

const THREE_TO_ONE_AA: Readonly<Record<string, string>> = {
  ala: "A", arg: "R", asn: "N", asp: "D", cys: "C",
  glu: "E", gln: "Q", gly: "G", his: "H", ile: "I",
  leu: "L", lys: "K", met: "M", phe: "F", pro: "P",
  ser: "S", thr: "T", trp: "W", tyr: "Y", val: "V",
};

const PEPTIDE_N_CAPS: Readonly<Record<string, { readonly helm: string; readonly delta: Partial<ElementCounts> }>> = {
  H: { helm: "", delta: { H: 1 } },
  Ac: { helm: "[ac]", delta: { C: 2, H: 3, O: 1 } },
  For: { helm: "[for]", delta: { C: 1, H: 1, O: 1 } },
  Boc: { helm: "[Boc]", delta: { C: 5, H: 9, O: 2 } },
  Fmoc: { helm: "[Fmoc]", delta: { C: 15, H: 11, O: 2 } },
  Bz: { helm: "[Bz]", delta: { C: 7, H: 5, O: 1 } },
};

const PEPTIDE_C_CAPS: Readonly<Record<string, { readonly helm: string; readonly delta: Partial<ElementCounts> }>> = {
  OH: { helm: "", delta: { O: 1, H: 1 } },
  NH2: { helm: "[am]", delta: { N: 1, H: 2 } },
  OMe: { helm: "[OMe]", delta: { C: 1, H: 3, O: 1 } },
  OEt: { helm: "[OEt]", delta: { C: 2, H: 5, O: 1 } },
};

// Free nucleosides (5'-OH, 3'-OH)
const DNA_NUCLEOSIDES: Readonly<Record<string, Partial<ElementCounts>>> = {
  A: { C: 10, H: 13, N: 5, O: 3 },
  C: { C: 9, H: 13, N: 3, O: 4 },
  G: { C: 10, H: 13, N: 5, O: 4 },
  T: { C: 10, H: 14, N: 2, O: 5 },
  U: { C: 9, H: 12, N: 2, O: 5 },
};

const RNA_NUCLEOSIDES: Readonly<Record<string, Partial<ElementCounts>>> = {
  A: { C: 10, H: 13, N: 5, O: 4 },
  C: { C: 9, H: 13, N: 3, O: 5 },
  G: { C: 10, H: 13, N: 5, O: 5 },
  U: { C: 9, H: 12, N: 2, O: 6 },
  T: { C: 10, H: 14, N: 2, O: 6 },
};

const MODE_META: readonly {
  readonly id: HelmBuilderMode;
  readonly label: string;
  readonly placeholder: string;
  readonly hint: string;
}[] = [
  {
    id: "peptide",
    label: "Peptide",
    placeholder: "Ac-RGD-NH2, Ala-Gly-Ser, Cyclo(RGDfV), or PEPTIDE1{A.G.S}$$$$",
    hint: "Supports 1-letter (RGD), 3-letter (Ala-Gly-Ser), lowercase D-residues (f -> dF), N/C caps (Ac-, -NH2), and HELM 1.0.",
  },
  {
    id: "dna",
    label: "DNA",
    placeholder: "5'-ATCGAT-3' or RNA1{d(A)P.d(T)P.d(C)P.d(G)P.d(A)P.d(T)}$$$$",
    hint: "Deoxyribonucleotide strand with phosphodiester (or * phosphorothioate) backbone.",
  },
  {
    id: "rna",
    label: "RNA",
    placeholder: "5'-GCAUGC-3' or RNA1{R(G)P.R(C)P.R(A)P.R(U)P.R(G)P.R(C)}$$$$",
    hint: "Ribonucleotide strand with 2'-OH ribose backbone.",
  },
  {
    id: "modified_oligo",
    label: "Modified Oligo / Phosphorothioate",
    placeholder: "5'-mA*mG*C*U-3' or 5'-mA*fG*mC*fU*mA*mG-3'",
    hint: "Prefix m = 2'-OMe, f = 2'-F, + or l = LNA, d = DNA, * = phosphorothioate ([sP]), 5'-PO4 = 5'-phosphate.",
  },
];

export interface HelmPresetSpec {
  readonly id: string;
  readonly label: string;
  readonly subtitle: string;
  readonly mode: HelmBuilderMode;
  readonly sequence: string;
  readonly cyclic: boolean;
}

export const HELM_BUILDER_PRESETS: readonly HelmPresetSpec[] = [
  {
    id: "cyclo-rgdfv",
    label: "Cyclo(RGDfV)",
    subtitle: "Cyclic pentapeptide · D-Phe",
    mode: "peptide",
    sequence: "RGDfV",
    cyclic: true,
  },
  {
    id: "glutathione",
    label: "Glutathione",
    subtitle: "H-Glu-Cys-Gly-OH · antioxidant",
    mode: "peptide",
    sequence: "H-Glu-Cys-Gly-OH",
    cyclic: false,
  },
  {
    id: "sirna-6mer",
    label: "siRNA 6-mer",
    subtitle: "2'-OMe / 2'-F / PS oligo",
    mode: "modified_oligo",
    sequence: "5'-mA*mG*C*U*mA*mG-3'",
    cyclic: false,
  },
  {
    id: "dna-6mer",
    label: "DNA 6-mer",
    subtitle: "5'-ATCGAT-3' hexamer",
    mode: "dna",
    sequence: "5'-ATCGAT-3'",
    cyclic: false,
  },
];

function buildEsiTable(mono: number, avg: number): HelmEsiIon[] {
  const rows: HelmEsiIon[] = [
    {
      label: "[M+H]⁺",
      polarity: "positive",
      charge: 1,
      monoisotopicMz: mono + PROTON_MASS,
      averageMz: avg + PROTON_MASS,
    },
    {
      label: "[M+2H]²⁺",
      polarity: "positive",
      charge: 2,
      monoisotopicMz: (mono + 2 * PROTON_MASS) / 2,
      averageMz: (avg + 2 * PROTON_MASS) / 2,
    },
    {
      label: "[M+3H]³⁺",
      polarity: "positive",
      charge: 3,
      monoisotopicMz: (mono + 3 * PROTON_MASS) / 3,
      averageMz: (avg + 3 * PROTON_MASS) / 3,
    },
    {
      label: "[M-H]⁻",
      polarity: "negative",
      charge: -1,
      monoisotopicMz: mono - PROTON_MASS,
      averageMz: avg - PROTON_MASS,
    },
    {
      label: "[M-2H]²⁻",
      polarity: "negative",
      charge: -2,
      monoisotopicMz: (mono - 2 * PROTON_MASS) / 2,
      averageMz: (avg - 2 * PROTON_MASS) / 2,
    },
    {
      label: "[M-3H]³⁻",
      polarity: "negative",
      charge: -3,
      monoisotopicMz: (mono - 3 * PROTON_MASS) / 3,
      averageMz: (avg - 3 * PROTON_MASS) / 3,
    },
  ];
  return rows;
}

function stripCycloWrapper(s: string): string | null {
  let prefixLen = 0;
  if (/^cyclo\(/i.test(s)) {
    prefixLen = 6;
  } else if (s.startsWith("c(")) {
    prefixLen = 2;
  } else {
    return null;
  }
  if (!s.endsWith(")")) return null;
  let depth = 0;
  for (let i = prefixLen - 1; i < s.length; i++) {
    const ch = s[i];
    if (ch === "(") {
      depth += 1;
    } else if (ch === ")") {
      depth -= 1;
      if (depth === 0) {
        return i === s.length - 1 ? s.slice(prefixLen, -1) : null;
      }
    }
  }
  return null;
}

function splitDisulfideTag(
  tok: string,
): { readonly ok: true; readonly core: string; readonly tag: string | null } | { readonly ok: false } {
  const openParen = tok.indexOf("(");
  if (openParen >= 0) {
    if (
      !tok.endsWith(")") ||
      tok.indexOf(")") !== tok.length - 1 ||
      openParen + 1 >= tok.length - 1
    ) {
      return { ok: false };
    }
    return { ok: true, core: tok.slice(0, openParen), tag: tok.slice(openParen + 1, -1) };
  }
  const openBracket = tok.indexOf("[");
  if (openBracket >= 0) {
    if (
      !tok.endsWith("]") ||
      tok.indexOf("]") !== tok.length - 1 ||
      openBracket + 1 >= tok.length - 1
    ) {
      return { ok: false };
    }
    return { ok: true, core: tok.slice(0, openBracket), tag: tok.slice(openBracket + 1, -1) };
  }
  return { ok: true, core: tok, tag: null };
}

function isTitleCaseThreeLetter(s: string): boolean {
  return /^[A-Z][a-z]{2}$/.test(s);
}

function isPlainThreeLetterResidueToken(tok: string): boolean {
  const split = splitDisulfideTag(tok);
  if (!split.ok) return false;
  return split.core.length === 3 && Boolean(THREE_TO_ONE_AA[split.core.toLowerCase()]);
}

function isThreeLetterResidueToken(tok: string): boolean {
  const split = splitDisulfideTag(tok);
  if (!split.ok) return false;
  const core = split.core;
  const matchesThree = (s: string): boolean =>
    s.length === 3 && Boolean(THREE_TO_ONE_AA[s.toLowerCase()]);
  if (matchesThree(core)) return true;
  return core.length === 4 && core.startsWith("d") && matchesThree(core.slice(1));
}

function startsWithThreeLetterResidue(rest: string): boolean {
  const parts = rest.split("-").map((p) => p.trim());
  const first = parts[0];
  if (!first) return false;
  if (
    (first === "D" || first === "d" || first === "L" || first === "l") &&
    parts.length >= 2
  ) {
    const second = parts[1] ?? "";
    return isPlainThreeLetterResidueToken(second);
  }
  return isThreeLetterResidueToken(first);
}

function parseHelmNCap(raw: string): string | null {
  const trimmed = raw.trim();
  const bracketed = trimmed.startsWith("[") && trimmed.endsWith("]");
  const clean = bracketed ? trimmed.slice(1, -1) : trimmed;
  switch (clean) {
    case "Ac":
    case "ac":
      return "Ac";
    case "AC":
      return bracketed ? "Ac" : null;
    case "For":
    case "for":
    case "HCO":
      return "For";
    case "Boc":
    case "boc":
    case "BOC":
      return "Boc";
    case "Fmoc":
    case "fmoc":
    case "FMOC":
      return "Fmoc";
    case "Bz":
    case "bz":
      return "Bz";
    default:
      return null;
  }
}

function parseTextNCap(raw: string): string | null {
  const trimmed = raw.trim();
  switch (trimmed) {
    case "Ac":
    case "ac":
      return "Ac";
    case "For":
    case "for":
    case "HCO":
      return "For";
    case "Boc":
    case "boc":
    case "BOC":
      return "Boc";
    case "Fmoc":
    case "fmoc":
    case "FMOC":
      return "Fmoc";
    case "Bz":
    case "bz":
      return "Bz";
    default:
      return null;
  }
}

function parseCCapToken(raw: string): string | null {
  const trimmed = raw.trim();
  const clean =
    trimmed.startsWith("[") && trimmed.endsWith("]") ? trimmed.slice(1, -1) : trimmed;
  switch (clean) {
    case "OH":
    case "oh":
      return "OH";
    case "NH2":
    case "nh2":
    case "am":
    case "CONH2":
      return "NH2";
    case "OMe":
    case "ome":
      return "OMe";
    case "OEt":
    case "oet":
      return "OEt";
    default:
      return null;
  }
}

function parsePeptideToken(rawToken: string): {
  readonly baseKey: string;
  readonly isD: boolean;
  readonly helmSymbol: string;
  readonly displayLabel: string;
  readonly disulfideTag: string | null;
} | null {
  const trimmed = rawToken.trim();
  const unwrapped =
    trimmed.startsWith("[") && trimmed.endsWith("]") && !trimmed.slice(1, -1).includes("[")
      ? trimmed.slice(1, -1)
      : trimmed;
  const split = splitDisulfideTag(unwrapped);
  if (!split.ok) return null;
  const clean = split.core;
  const disulfideTag = split.tag;
  if (!clean) return null;

  // Explicit hyphenated `D-Phe` / `d-Phe` / `L-Phe`
  const dHyphen = /^([dDlL])-([A-Za-z]{3})$/.exec(clean);
  if (dHyphen && dHyphen[1] && dHyphen[2]) {
    const mapped = THREE_TO_ONE_AA[dHyphen[2].toLowerCase()];
    if (mapped && AMINO_ACID_RESIDUES[mapped]) {
      const isD = dHyphen[1].toLowerCase() === "d" && mapped !== "G";
      return {
        baseKey: mapped,
        isD,
        helmSymbol: isD ? `[d${mapped}]` : mapped,
        displayLabel: `${isD ? "d" : ""}${AMINO_ACID_RESIDUES[mapped]?.name ?? mapped}`,
        disulfideTag,
      };
    }
    return null;
  }

  // 2-char D-1-letter (`dA`..`dY`) matching helm.rs
  if (clean.length === 2 && clean.startsWith("d")) {
    const ch = clean[1] ?? "";
    if (/^[A-Z]$/.test(ch) && AMINO_ACID_RESIDUES[ch]) {
      const isD = ch !== "G";
      return {
        baseKey: ch,
        isD,
        helmSymbol: isD ? `[d${ch}]` : ch,
        displayLabel: `${isD ? "d" : ""}${AMINO_ACID_RESIDUES[ch]?.name ?? ch}`,
        disulfideTag,
      };
    }
    return null;
  }

  // 4-char D-3-letter (`dAla`..`dTyr`) matching helm.rs
  if (clean.length === 4 && clean.startsWith("d")) {
    const mapped = THREE_TO_ONE_AA[clean.slice(1).toLowerCase()];
    if (mapped && AMINO_ACID_RESIDUES[mapped]) {
      const isD = mapped !== "G";
      return {
        baseKey: mapped,
        isD,
        helmSymbol: isD ? `[d${mapped}]` : mapped,
        displayLabel: `${isD ? "d" : ""}${AMINO_ACID_RESIDUES[mapped]?.name ?? mapped}`,
        disulfideTag,
      };
    }
    return null;
  }

  // Single lowercase letter indicates D-amino acid (e.g. f in RGDfV)
  if (clean.length === 1 && /^[a-z]$/.test(clean)) {
    const upper = clean.toUpperCase();
    if (AMINO_ACID_RESIDUES[upper]) {
      const isD = upper !== "G";
      return {
        baseKey: upper,
        isD,
        helmSymbol: isD ? `[d${upper}]` : upper,
        displayLabel: `${isD ? "d" : ""}${AMINO_ACID_RESIDUES[upper]?.name ?? upper}`,
        disulfideTag,
      };
    }
    return null;
  }

  // Single uppercase letter
  if (clean.length === 1 && AMINO_ACID_RESIDUES[clean]) {
    return {
      baseKey: clean,
      isD: false,
      helmSymbol: clean,
      displayLabel: AMINO_ACID_RESIDUES[clean]?.name ?? clean,
      disulfideTag,
    };
  }

  // Three-letter canonical amino acid code (`Ala`..`Tyr`)
  if (clean.length === 3) {
    const mapped = THREE_TO_ONE_AA[clean.toLowerCase()];
    if (mapped && AMINO_ACID_RESIDUES[mapped]) {
      return {
        baseKey: mapped,
        isD: false,
        helmSymbol: mapped,
        displayLabel: AMINO_ACID_RESIDUES[mapped]?.name ?? mapped,
        disulfideTag,
      };
    }
  }

  return null;
}

function parsePeptideInput(
  rawInput: string,
  cyclicRequested: boolean,
): HelmAnalysisResult {
  const fail = (error: string, cyc = cyclicRequested, nc = "H", cc = "OH"): HelmAnalysisResult => ({
    ok: false,
    error,
    mode: "peptide",
    cyclic: cyc,
    nCap: nc,
    cCap: cc,
    monomers: [],
    helm: "",
    canonicalSequence: "",
    formulaAscii: "",
    formulaFormatted: "",
    monoisotopicMw: 0,
    averageMw: 0,
    esiIons: [],
  });

  const trimmed = rawInput.trim();
  if (!trimmed) {
    return fail("Enter a peptide sequence (e.g. Ac-RGD-NH2, Ala-Gly-Ser) or HELM 1.0 notation.");
  }

  let cyclic = cyclicRequested;
  let nCap = "H";
  let cCap = "OH";
  let residueTokens: string[] = [];
  const explicitDisulfides: Array<readonly [number, number]> = [];

  // 1. Check HELM 1.0 input: PEPTIDE1{...}$...$$$
  const helmMatch = /^PEPTIDE\d+\{([^}]+)\}\$([^$]*)/i.exec(trimmed);
  if (helmMatch && helmMatch[1]) {
    const rawTokens = helmMatch[1].split(".").map((t) => t.trim());
    if (rawTokens.length === 0 || rawTokens.some((t) => !t)) {
      return fail(`Malformed HELM peptide monomer list "${helmMatch[1]}".`, cyclic, nCap, cCap);
    }
    let startIdx = 0;
    let endIdx = rawTokens.length;
    const maybeN = parseHelmNCap(rawTokens[0] ?? "");
    if (maybeN) {
      nCap = maybeN;
      startIdx = 1;
    }
    if (endIdx > startIdx) {
      const maybeC = parseCCapToken(rawTokens[endIdx - 1] ?? "");
      if (maybeC) {
        cCap = maybeC;
        endIdx -= 1;
      }
    }
    residueTokens = rawTokens.slice(startIdx, endIdx);
    const nRes = residueTokens.length;

    const connSection = (helmMatch[2] ?? "").trim();
    if (connSection) {
      for (const rawConn of connSection.split("|")) {
        const conn = rawConn.trim();
        if (!conn) continue;
        const parts = conn.split(",").map((p) => p.trim());
        if (parts.length !== 3) {
          return fail(`Malformed HELM connection "${conn}".`, cyclic, nCap, cCap);
        }
        const pairMatch = /^(\d+)\s*:\s*(R\d+)\s*-\s*(\d+)\s*:\s*(R\d+)$/i.exec(parts[2] ?? "");
        if (!pairMatch) {
          return fail(`Malformed HELM attachment pair "${parts[2] ?? ""}".`, cyclic, nCap, cCap);
        }
        const posA = Number(pairMatch[1]);
        const attA = (pairMatch[2] ?? "").toUpperCase();
        const posB = Number(pairMatch[3]);
        const attB = (pairMatch[4] ?? "").toUpperCase();
        if (posA <= startIdx || posB <= startIdx) {
          return fail(
            `HELM connection "${conn}" references a terminal cap instead of a residue.`,
            cyclic,
            nCap,
            cCap,
          );
        }
        const resA = posA - startIdx;
        const resB = posB - startIdx;
        if (resA > nRes || resB > nRes) {
          return fail(
            `HELM connection "${conn}" residue index out of bounds (len ${nRes}).`,
            cyclic,
            nCap,
            cCap,
          );
        }
        if (
          ((attA === "R1" && attB === "R2") || (attA === "R2" && attB === "R1")) &&
          ((resA === 1 && resB === nRes) || (resB === 1 && resA === nRes))
        ) {
          cyclic = true;
        } else if (attA === "R3" && attB === "R3") {
          explicitDisulfides.push([resA, resB]);
        } else {
          return fail(
            `Unsupported HELM peptide connection "${conn}" (expected head-to-tail R1-R2 or disulfide R3-R3).`,
            cyclic,
            nCap,
            cCap,
          );
        }
      }
    }
  } else {
    let working = trimmed;
    const cycloInner = stripCycloWrapper(working);
    if (cycloInner !== null) {
      cyclic = true;
      working = cycloInner.trim();
    }
    if (!working) {
      return fail("Peptide sequence is empty.", cyclic, nCap, cCap);
    }

    // Parse optional C-terminal cap (`-NH2`, `-OH`, `-OMe`, `-OEt`) BEFORE N-terminal cap
    // so short peptides like `AC-NH2`, `H-NH2`, and `H-OH` never lose their residue body.
    const lastDash = working.lastIndexOf("-");
    if (lastDash > 0) {
      const maybeC = parseCCapToken(working.slice(lastDash + 1));
      if (maybeC) {
        cCap = maybeC;
        working = working.slice(0, lastDash).trim();
      }
    }

    // Parse optional N-terminal cap (`Ac-`, `For-`, `Boc-`, `Fmoc-`, `Bz-`, and `H-` ONLY before
    // a 3-letter residue such as `H-Ala-Gly-OH`, `H-D-Ala-Gly-OH`, `H-ALA-OH`, or `H-D-ALA-OH`).
    let strippedFreeH = false;
    const firstDash = working.indexOf("-");
    if (firstDash > 0) {
      const firstTok = working.slice(0, firstDash).trim();
      const rest = working.slice(firstDash + 1).trim();
      const maybeN = parseTextNCap(firstTok);
      if (maybeN) {
        nCap = maybeN;
        working = rest;
      } else if (firstTok === "H" && startsWithThreeLetterResidue(rest)) {
        nCap = "H";
        working = rest;
        strippedFreeH = true;
      }
    }

    if (!working) {
      return fail("Peptide sequence contains caps but no amino acid residues.", cyclic, nCap, cCap);
    }

    if (strippedFreeH || working.includes("-")) {
      const rawParts = working.split("-").map((p) => p.trim());
      if (rawParts.some((p) => !p)) {
        return fail(`Malformed peptide sequence "${working}" with empty hyphenated token.`, cyclic, nCap, cCap);
      }
      for (let i = 0; i < rawParts.length; i++) {
        const part = rawParts[i] ?? "";
        if (
          (part.toUpperCase() === "D" || part.toUpperCase() === "L") &&
          i + 1 < rawParts.length
        ) {
          const nextPart = rawParts[i + 1] ?? "";
          const nextSplit = splitDisulfideTag(nextPart);
          if (
            nextSplit.ok &&
            nextSplit.core.length === 3 &&
            THREE_TO_ONE_AA[nextSplit.core.toLowerCase()]
          ) {
            residueTokens.push(`${part}-${nextPart}`);
            i += 1;
            continue;
          }
        }
        residueTokens.push(part);
      }
    } else {
      // Compact body: allow a single strict Title-case 3-letter code (`Ala`, `Cys(1)`, `dAla`, `dCys(1)`),
      // while keeping all-caps (`ALA`) and mixed-case D-tripeptides (`ASp`, `AlA`, `VAl`, `CYs`, `ala`, `dALA`)
      // as compact 1-letter streams matching crates/chem-model/src/helm.rs.
      const compactSplit = splitDisulfideTag(working);
      if (
        compactSplit.ok &&
        isTitleCaseThreeLetter(compactSplit.core) &&
        THREE_TO_ONE_AA[compactSplit.core.toLowerCase()]
      ) {
        residueTokens.push(working);
      } else if (
        compactSplit.ok &&
        compactSplit.core.length === 4 &&
        compactSplit.core.startsWith("d") &&
        isTitleCaseThreeLetter(compactSplit.core.slice(1)) &&
        THREE_TO_ONE_AA[compactSplit.core.slice(1).toLowerCase()]
      ) {
        residueTokens.push(working);
      } else {
        for (let i = 0; i < working.length; ) {
          const ch = working[i] ?? "";
          if (/\s/.test(ch)) {
            i += 1;
            continue;
          }
          let tok = "";
          if (ch === "d" && i + 1 < working.length && /^[A-Z]$/.test(working[i + 1] ?? "")) {
            tok = working.slice(i, i + 2);
            i += 2;
          } else {
            tok = ch;
            i += 1;
          }
          // Preserve optional inline disulfide annotation like C(1) / C[1] / c(1)
          if (i < working.length && (working[i] === "(" || working[i] === "[")) {
            const closeCh = working[i] === "(" ? ")" : "]";
            const closeIdx = working.indexOf(closeCh, i + 1);
            if (closeIdx === -1 || closeIdx === i + 1) {
              return fail(`Unterminated disulfide annotation in "${working}".`, cyclic, nCap, cCap);
            }
            tok += working.slice(i, closeIdx + 1);
            i = closeIdx + 1;
          }
          residueTokens.push(tok);
        }
      }
    }
  }

  if (residueTokens.length === 0) {
    return fail("No amino acid residues found in sequence.", cyclic, nCap, cCap);
  }

  if (cyclic) {
    if (residueTokens.length < 2) {
      return fail("Cyclic peptide requires at least 2 amino acid residues.", cyclic, nCap, cCap);
    }
    if (nCap !== "H" || cCap !== "OH") {
      return fail(
        "Head-to-tail cyclic peptide cannot carry N- or C-terminal caps (remove caps like Ac- / -NH2).",
        cyclic,
        nCap,
        cCap,
      );
    }
  }

  const counts = emptyCounts();
  const monomers: ParsedBiopolymerMonomer[] = [];
  const parsedResidues: Array<{ readonly baseKey: string; readonly disulfideTag: string | null }> = [];

  for (let i = 0; i < residueTokens.length; i++) {
    const raw = residueTokens[i] ?? "";
    const parsed = parsePeptideToken(raw);
    if (!parsed) {
      return fail(
        `Unrecognized peptide monomer "${raw}". Use 1-letter (RGD), 3-letter (Ala-Gly-Ser), or D-isomers (dF / D-Phe).`,
        cyclic,
        nCap,
        cCap,
      );
    }
    parsedResidues.push({ baseKey: parsed.baseKey, disulfideTag: parsed.disulfideTag });
    const spec = AMINO_ACID_RESIDUES[parsed.baseKey];
    if (spec) addCounts(counts, spec.formula);
    monomers.push({
      code: parsed.isD ? `d${parsed.baseKey}` : parsed.baseKey,
      helmSymbol: parsed.helmSymbol,
      displayLabel: parsed.displayLabel,
      kind: "amino_acid",
      linkageAfter: i < residueTokens.length - 1 ? "peptide" : undefined,
    });
  }

  // Validate disulfide bridges (inline Cys(tag) and explicit HELM R3-R3 connections) matching helm.rs
  const rawBridges: Array<readonly [number, number]> = [...explicitDisulfides];
  const tagged = new Map<string, number[]>();
  for (let i = 0; i < parsedResidues.length; i++) {
    const res = parsedResidues[i]!;
    if (res.disulfideTag) {
      if (res.baseKey !== "C") {
        return fail(
          `Disulfide bridge tag "${res.disulfideTag}" can only be applied to Cys, not ${AMINO_ACID_RESIDUES[res.baseKey]?.name ?? res.baseKey}.`,
          cyclic,
          nCap,
          cCap,
        );
      }
      const list = tagged.get(res.disulfideTag) ?? [];
      list.push(i + 1);
      tagged.set(res.disulfideTag, list);
    }
  }
  for (const [tag, positions] of tagged.entries()) {
    if (positions.length !== 2) {
      return fail(
        `Disulfide bridge tag "${tag}" must link exactly 2 Cys residues (found ${positions.length}).`,
        cyclic,
        nCap,
        cCap,
      );
    }
    rawBridges.push([positions[0]!, positions[1]!]);
  }
  const bridgedPositions = new Set<number>();
  const normalizedBridges: Array<readonly [number, number]> = [];
  for (const [a, b] of rawBridges) {
    if (a <= 0 || b <= 0 || a > parsedResidues.length || b > parsedResidues.length || a === b) {
      return fail(
        `Invalid disulfide bridge between positions ${a} and ${b} in ${parsedResidues.length}-residue peptide.`,
        cyclic,
        nCap,
        cCap,
      );
    }
    if (parsedResidues[a - 1]?.baseKey !== "C" || parsedResidues[b - 1]?.baseKey !== "C") {
      return fail(`Disulfide bridge (${a}, ${b}) requires Cys at both positions.`, cyclic, nCap, cCap);
    }
    const pair: readonly [number, number] = a < b ? [a, b] : [b, a];
    if (bridgedPositions.has(pair[0]) || bridgedPositions.has(pair[1])) {
      return fail(
        `Cys residue participates in multiple disulfide bridges near (${pair[0]}, ${pair[1]}).`,
        cyclic,
        nCap,
        cCap,
      );
    }
    bridgedPositions.add(pair[0]);
    bridgedPositions.add(pair[1]);
    normalizedBridges.push(pair);
  }
  normalizedBridges.sort((x, y) => x[0] - y[0] || x[1] - y[1]);

  if (!cyclic) {
    addCounts(counts, PEPTIDE_N_CAPS[nCap]?.delta ?? { H: 1 });
    addCounts(counts, PEPTIDE_C_CAPS[cCap]?.delta ?? { O: 1, H: 1 });
  }
  for (let i = 0; i < normalizedBridges.length; i++) {
    counts.H -= 2;
  }

  const helmMonomers: string[] = [];
  let offset = 0;
  if (!cyclic && PEPTIDE_N_CAPS[nCap]?.helm) {
    helmMonomers.push(PEPTIDE_N_CAPS[nCap]?.helm ?? "");
    offset = 1;
  }
  for (const m of monomers) helmMonomers.push(m.helmSymbol);
  if (!cyclic && PEPTIDE_C_CAPS[cCap]?.helm) {
    helmMonomers.push(PEPTIDE_C_CAPS[cCap]?.helm ?? "");
  }

  const connections: string[] = [];
  if (cyclic && monomers.length >= 2) {
    connections.push(`PEPTIDE1,PEPTIDE1,${1 + offset}:R1-${monomers.length + offset}:R2`);
  }
  for (const [a, b] of normalizedBridges) {
    connections.push(`PEPTIDE1,PEPTIDE1,${a + offset}:R3-${b + offset}:R3`);
  }
  const helm = `PEPTIDE1{${helmMonomers.join(".")}}$${connections.join("|")}$$$`;

  const seqBody = monomers.map((m) => m.displayLabel).join("-");
  const canonicalSequence = cyclic
    ? `cyclo(${seqBody})`
    : `${nCap}-${seqBody}-${cCap}`;

  const formulaAscii = formatHillFormula(counts);
  const { mono, avg } = computeMasses(counts);

  return {
    ok: true,
    mode: "peptide",
    cyclic,
    nCap: cyclic ? "Cyclic" : nCap,
    cCap: cyclic ? "Cyclic" : cCap,
    monomers,
    helm,
    canonicalSequence,
    formulaAscii,
    formulaFormatted: formatChemTypography(formulaAscii),
    monoisotopicMw: mono,
    averageMw: avg,
    esiIons: buildEsiTable(mono, avg),
  };
}

function resolveOligoSugar(
  mode: Exclude<HelmBuilderMode, "peptide">,
  explicitSugar: "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna" | null,
  base: string,
): { readonly ok: true; readonly sugar: "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna" } | { readonly ok: false; readonly error: string } {
  if (mode === "dna") {
    if (base === "U") {
      return { ok: false, error: "Uracil (U) is not valid in canonical DNA mode; switch to RNA or Modified Oligo." };
    }
    if (explicitSugar !== null && explicitSugar !== "dna") {
      return { ok: false, error: "Sugar modifications (m/f/+/r) require Modified Oligo mode." };
    }
    return { ok: true, sugar: "dna" };
  }
  if (mode === "rna") {
    if (base === "T") {
      return { ok: false, error: "Thymine (T) is not valid in canonical RNA mode; switch to DNA or Modified Oligo." };
    }
    if (explicitSugar !== null && explicitSugar !== "rna") {
      return { ok: false, error: "Sugar modifications (m/f/+/d) require Modified Oligo mode." };
    }
    return { ok: true, sugar: "rna" };
  }
  return {
    ok: true,
    sugar: explicitSugar ?? (base === "T" ? "dna" : "rna"),
  };
}

function parseNucleicInput(
  rawInput: string,
  mode: Exclude<HelmBuilderMode, "peptide">,
  cyclicRequested: boolean,
): HelmAnalysisResult {
  const fail = (
    error: string,
    cyc = cyclicRequested,
    has5P = false,
    has3P = false,
  ): HelmAnalysisResult => ({
    ok: false,
    error,
    mode,
    cyclic: cyc,
    nCap: has5P ? "5'-PO4" : "5'-OH",
    cCap: has3P ? "3'-PO4" : "3'-OH",
    monomers: [],
    helm: "",
    canonicalSequence: "",
    formulaAscii: "",
    formulaFormatted: "",
    monoisotopicMw: 0,
    averageMw: 0,
    esiIons: [],
  });

  const trimmed = rawInput.trim();
  if (!trimmed) {
    return fail("Enter a nucleotide sequence (e.g. 5'-ATCGAT-3' or 5'-mA*mG*C*U-3') or HELM 1.0 notation.");
  }

  let cyclic = cyclicRequested;
  let has5PrimePhosphate = false;
  let has3PrimePhosphate = false;
  const parsedMonomers: {
    readonly base: string;
    readonly sugar: "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna";
    linkageAfter: "po" | "ps";
  }[] = [];

  // 1. Check HELM 1.0 RNA1{...}$...$$$ or DNA1{...}$...$$$
  const helmMatch = /^(?:RNA|DNA)\d+\{([^}]+)\}\$([^$]*)/i.exec(trimmed);
  if (helmMatch && helmMatch[1]) {
    const connSection = (helmMatch[2] ?? "").trim();
    if (/(?:RNA|DNA)\d+,\s*(?:RNA|DNA)\d+/i.test(connSection)) cyclic = true;
    const units = helmMatch[1].split(".").map((u) => u.trim()).filter(Boolean);
    for (let i = 0; i < units.length; i++) {
      const unit = units[i] ?? "";
      if (i === 0 && /^(?:P|\[sP\])$/i.test(unit)) {
        has5PrimePhosphate = true;
        continue;
      }
      const m = /^(\[[A-Za-z0-9'_+-]+\]|[A-Za-z])\(([ACGTU])\)(P|\[sP\])?$/.exec(unit);
      if (!m || !m[1] || !m[2]) {
        return fail(
          `Could not parse HELM nucleotide token "${unit}". Expected uppercase base like R(A)P or [mR](A)[sP].`,
          cyclic,
          has5PrimePhosphate,
          has3PrimePhosphate,
        );
      }
      const sugarTok = m[1].replace(/^\[|\]$/g, "");
      const base = m[2];
      const phosTok = (m[3] ?? "").replace(/^\[|\]$/g, "");
      let explicitSugar: "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna" | null = null;
      if (sugarTok === "R") explicitSugar = "rna";
      else if (sugarTok === "dR" || sugarTok === "d") explicitSugar = "dna";
      else if (sugarTok === "mR" || sugarTok === "2'-OMe") explicitSugar = "ome_rna";
      else if (sugarTok === "fR" || sugarTok === "2'-F") explicitSugar = "fluoro_rna";
      else if (sugarTok === "LR" || sugarTok === "lR" || sugarTok === "LNA") explicitSugar = "lna";
      else {
        return fail(`Unsupported HELM sugar monomer "${sugarTok}" in "${unit}".`, cyclic, has5PrimePhosphate, has3PrimePhosphate);
      }
      const resolved = resolveOligoSugar(mode, explicitSugar, base);
      if (!resolved.ok) {
        return fail(resolved.error, cyclic, has5PrimePhosphate, has3PrimePhosphate);
      }
      if (i === units.length - 1 && !connSection && (phosTok === "P" || phosTok === "sP")) {
        has3PrimePhosphate = true;
      }
      parsedMonomers.push({
        base,
        sugar: resolved.sugar,
        linkageAfter: phosTok === "sP" ? "ps" : "po",
      });
    }
  } else {
    let working = trimmed;
    const cycloInner = stripCycloWrapper(working);
    if (cycloInner !== null) {
      cyclic = true;
      working = cycloInner.trim();
    }
    working = working.replace(/^5['′][-\s]?/, "");
    working = working.replace(/[-\s]?3['′]$/, "");
    if (/^(?:PO4|po4|PO₄|po₄)[-\s]?/.test(working)) {
      has5PrimePhosphate = true;
      working = working.replace(/^(?:PO4|po4|PO₄|po₄)[-\s]?/, "").trim();
    } else if (/^[pP]-/.test(working)) {
      has5PrimePhosphate = true;
      working = working.slice(2).trim();
    } else if (working.startsWith("p") && working.length > 1) {
      has5PrimePhosphate = true;
      working = working.slice(1).trim();
    }
    if (/(?:-(?:PO4|po4|PO₄|po₄|p|P))$/.test(working)) {
      has3PrimePhosphate = true;
      working = working.replace(/(?:-(?:PO4|po4|PO₄|po₄|p|P))$/, "").trim();
    }

    // Normalize verbose sugar tags matching helm.rs
    working = working
      .replace(/2'-OMe-|2'-ome-|2'OMe-|OMe-/g, "m")
      .replace(/2'-F-|2'F-/g, "f")
      .replace(/LNA-|lna-/g, "+");

    let pendingLinker: "po" | "ps" | null = null;
    let pos = 0;
    while (pos < working.length) {
      const ch = working[pos] ?? "";
      if (/\s/.test(ch)) {
        pos += 1;
        continue;
      }
      if (ch === "*") {
        if (parsedMonomers.length === 0 || pendingLinker !== null) {
          return fail(
            `Misplaced phosphorothioate "*" linkage in "${trimmed}".`,
            cyclic,
            has5PrimePhosphate,
            has3PrimePhosphate,
          );
        }
        pendingLinker = "ps";
        pos += 1;
        continue;
      }
      if (ch === "-") {
        if (parsedMonomers.length === 0 || pendingLinker !== null) {
          return fail(
            `Misplaced "-" linkage separator in "${trimmed}".`,
            cyclic,
            has5PrimePhosphate,
            has3PrimePhosphate,
          );
        }
        pendingLinker = "po";
        pos += 1;
        continue;
      }

      let explicitSugar: "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna" | null = null;
      if (ch === "m" || ch === "f" || ch === "d" || ch === "r" || ch === "l" || ch === "+") {
        if (pos + 1 >= working.length) {
          return fail(
            `Dangling nucleotide prefix "${ch}" in "${trimmed}".`,
            cyclic,
            has5PrimePhosphate,
            has3PrimePhosphate,
          );
        }
        if (ch === "m") explicitSugar = "ome_rna";
        else if (ch === "f") explicitSugar = "fluoro_rna";
        else if (ch === "d") explicitSugar = "dna";
        else if (ch === "r") explicitSugar = "rna";
        else explicitSugar = "lna";
        pos += 1;
      }

      const base = working[pos] ?? "";
      if (!/^[ACGTU]$/.test(base)) {
        return fail(
          `Invalid nucleobase "${base}" near "${working.slice(pos, pos + 4)}". Use uppercase A, C, G, T, U.`,
          cyclic,
          has5PrimePhosphate,
          has3PrimePhosphate,
        );
      }
      pos += 1;

      const resolved = resolveOligoSugar(mode, explicitSugar, base);
      if (!resolved.ok) {
        return fail(resolved.error, cyclic, has5PrimePhosphate, has3PrimePhosphate);
      }

      if (parsedMonomers.length > 0) {
        parsedMonomers[parsedMonomers.length - 1]!.linkageAfter = pendingLinker ?? "po";
      }
      pendingLinker = null;

      parsedMonomers.push({ base, sugar: resolved.sugar, linkageAfter: "po" });
    }

    if (pendingLinker !== null) {
      return fail(
        `Trailing linkage symbol at end of oligonucleotide "${trimmed}".`,
        cyclic,
        has5PrimePhosphate,
        has3PrimePhosphate,
      );
    }
  }

  if (parsedMonomers.length === 0) {
    return fail("No nucleotide monomers found in sequence.", cyclic, has5PrimePhosphate, has3PrimePhosphate);
  }

  if (cyclic) {
    if (parsedMonomers.length < 2) {
      return fail("Cyclic oligonucleotide requires at least 2 nucleotides.", cyclic, has5PrimePhosphate, has3PrimePhosphate);
    }
    if (has5PrimePhosphate || has3PrimePhosphate) {
      return fail(
        "Circular oligonucleotide cannot carry free 5'- or 3'-terminal phosphates.",
        cyclic,
        has5PrimePhosphate,
        has3PrimePhosphate,
      );
    }
  }

  const counts = emptyCounts();
  const monomers: ParsedBiopolymerMonomer[] = [];
  const helmUnits: string[] = [];
  if (has5PrimePhosphate && !cyclic) {
    helmUnits.push("P");
    addCounts(counts, { P: 1, O: 3, H: 1 });
  }
  if (has3PrimePhosphate && !cyclic) {
    addCounts(counts, { P: 1, O: 3, H: 1 });
  }

  const canonicalParts: string[] = [];

  for (let i = 0; i < parsedMonomers.length; i++) {
    const item = parsedMonomers[i];
    if (!item) continue;
    const isLast = i === parsedMonomers.length - 1;
    const baseFormula =
      item.sugar === "dna"
        ? DNA_NUCLEOSIDES[item.base] ?? DNA_NUCLEOSIDES.A
        : RNA_NUCLEOSIDES[item.base] ?? RNA_NUCLEOSIDES.A;
    if (baseFormula) addCounts(counts, baseFormula);

    if (item.sugar === "ome_rna") {
      addCounts(counts, { C: 1, H: 2 });
    } else if (item.sugar === "fluoro_rna") {
      addCounts(counts, { F: 1, O: -1, H: -1 });
    } else if (item.sugar === "lna") {
      addCounts(counts, { C: 1 });
    }

    const hasLinkage = !isLast || cyclic;
    if (hasLinkage) {
      if (item.linkageAfter === "ps") {
        addCounts(counts, { P: 1, O: 1, S: 1, H: -1 });
      } else {
        addCounts(counts, { P: 1, O: 2, H: -1 });
      }
    }

    const sugarHelm =
      item.sugar === "dna"
        ? "d"
        : item.sugar === "ome_rna"
          ? "[mR]"
          : item.sugar === "fluoro_rna"
            ? "[fR]"
            : item.sugar === "lna"
              ? "[LR]"
              : "R";
    const phosHelm = hasLinkage
      ? item.linkageAfter === "ps"
        ? "[sP]"
        : "P"
      : isLast && has3PrimePhosphate && !cyclic
        ? "P"
        : "";
    const helmSym = `${sugarHelm}(${item.base})${phosHelm}`;
    helmUnits.push(helmSym);

    const prefix =
      item.sugar === "dna"
        ? "d"
        : item.sugar === "ome_rna"
          ? "m"
          : item.sugar === "fluoro_rna"
            ? "f"
            : item.sugar === "lna"
              ? "+"
              : "";
    const label = `${prefix}${item.base}`;
    canonicalParts.push(!isLast && item.linkageAfter === "ps" ? `${label}*` : label);

    monomers.push({
      code: label,
      helmSymbol: helmSym,
      displayLabel: label,
      kind: item.sugar,
      linkageAfter: !isLast ? item.linkageAfter : undefined,
    });
  }

  const conn =
    cyclic && parsedMonomers.length >= 2
      ? `RNA1,RNA1,${parsedMonomers.length * 3}:R2-1:R1`
      : "";
  const helm = `RNA1{${helmUnits.join(".")}}$${conn}$$$`;
  const seqInner = canonicalParts.join("");
  const canonicalSequence = cyclic
    ? `cyclo(${seqInner})`
    : `${has5PrimePhosphate ? "5'-PO4-" : "5'-"}${seqInner}${has3PrimePhosphate ? "-PO4" : ""}-3'`;

  const formulaAscii = formatHillFormula(counts);
  const { mono, avg } = computeMasses(counts);

  return {
    ok: true,
    mode,
    cyclic,
    nCap: cyclic ? "Cyclic" : has5PrimePhosphate ? "5'-PO4" : "5'-OH",
    cCap: cyclic ? "Cyclic" : has3PrimePhosphate ? "3'-PO4" : "3'-OH",
    monomers,
    helm,
    canonicalSequence,
    formulaAscii,
    formulaFormatted: formatChemTypography(formulaAscii),
    monoisotopicMw: mono,
    averageMw: avg,
    esiIons: buildEsiTable(mono, avg),
  };
}

/**
 * Parses a peptide, DNA, RNA, modified oligonucleotide, or HELM 1.0 string into
 * exact neutral stoichiometry, monoisotopic/average MW, HELM 1.0, and ESI m/z table.
 */
export function analyzeBiopolymerSequence(
  rawInput: string,
  mode: HelmBuilderMode,
  cyclic: boolean,
): HelmAnalysisResult {
  const trimmed = rawInput.trim();
  if (/^PEPTIDE\d+\{/i.test(trimmed)) {
    return parsePeptideInput(trimmed, cyclic);
  }
  if (/^(?:RNA|DNA)\d+\{/i.test(trimmed)) {
    return parseNucleicInput(trimmed, mode === "peptide" ? "modified_oligo" : mode, cyclic);
  }
  if (mode === "peptide") {
    return parsePeptideInput(trimmed, cyclic);
  }
  return parseNucleicInput(trimmed, mode, cyclic);
}

const SCOPED_STYLES = `
.bs-helm-backdrop {
  z-index: 54;
  padding-top: 34px;
}

.bs-helm-dialog {
  width: 760px;
  max-width: 96vw;
  max-height: 91vh;
  padding: 0;
  gap: 0;
  overflow: hidden;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
}

.bs-helm-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-helm-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
}

.bs-helm-title-row {
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-helm-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
}

.bs-helm-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.28);
}

.bs-helm-sub {
  margin: 0;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-helm-body {
  padding: 14px 18px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 13px;
}

.bs-helm-mode-bar {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 3px;
  padding: 3px;
  border-radius: 9px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
}

@media (max-width: 640px) {
  .bs-helm-mode-bar {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

.bs-helm-mode-btn {
  border: none;
  background: transparent;
  color: var(--ink-secondary);
  border-radius: 6px;
  padding: 6px 8px;
  font-size: 11.5px;
  font-weight: 550;
  cursor: pointer;
  transition: background 100ms ease, color 100ms ease;
}

.bs-helm-mode-btn:hover {
  color: var(--ink-primary);
}

.bs-helm-mode-btn.is-active {
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-weight: 650;
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.09);
}

.bs-helm-presets-row {
  display: flex;
  align-items: center;
  gap: 6px;
  flex-wrap: wrap;
}

.bs-helm-presets-label {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-muted);
  margin-right: 2px;
}

.bs-helm-preset-chip {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 4px 9px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
  transition: border-color 100ms ease, background 100ms ease;
}

.bs-helm-preset-chip:hover {
  border-color: var(--accent);
  background: var(--bg-hover);
}

.bs-helm-preset-chip.is-active {
  border-color: var(--accent);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-helm-input-row {
  display: flex;
  align-items: stretch;
  gap: 8px;
}

.bs-helm-input {
  flex: 1;
  min-width: 0;
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 12.5px;
  outline: none;
  user-select: text;
}

.bs-helm-input:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-helm-cyclic-btn {
  display: inline-flex;
  align-items: center;
  gap: 6px;
  padding: 0 12px;
  border-radius: 8px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
  white-space: nowrap;
  transition: border-color 110ms ease, background 110ms ease, color 110ms ease;
}

.bs-helm-cyclic-btn:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-helm-cyclic-btn.is-on {
  border-color: var(--accent);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-helm-hint {
  font-size: 10.5px;
  color: var(--ink-muted);
  margin-top: -6px;
}

.bs-helm-error {
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid color-mix(in srgb, var(--danger) 42%, var(--border-subtle));
  background: var(--lint-error-bg);
  color: var(--danger);
  font-size: 11.5px;
}

.bs-helm-chain-box {
  padding: 10px 12px;
  border-radius: 9px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  display: flex;
  flex-direction: column;
  gap: 8px;
}

.bs-helm-chain-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  font-size: 10.5px;
  color: var(--ink-muted);
}

.bs-helm-beads {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-helm-cap {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 2px 6px;
  border-radius: 5px;
  background: var(--bg-chrome);
  border: 1px dashed var(--border-strong);
  color: var(--ink-muted);
}

.bs-helm-bead {
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 650;
  padding: 3px 8px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
}

.bs-helm-bead.is-amino_acid {
  border-color: rgba(var(--accent-rgb), 0.34);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-helm-bead.is-dna {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-helm-bead.is-rna {
  border-color: color-mix(in srgb, var(--ok) 38%, var(--border-subtle));
  background: color-mix(in srgb, var(--ok) 12%, var(--bg-elevated));
  color: var(--ok);
}

.bs-helm-bead.is-ome_rna,
.bs-helm-bead.is-fluoro_rna,
.bs-helm-bead.is-lna {
  border-color: color-mix(in srgb, var(--lint-warning) 44%, var(--border-subtle));
  background: var(--lint-warning-bg);
  color: var(--lint-warning);
}

.bs-helm-link {
  font-family: var(--font-mono);
  font-size: 10px;
  color: var(--ink-muted);
  font-weight: 650;
}

.bs-helm-link.is-ps {
  color: var(--lint-warning);
}

.bs-helm-string-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 6px 9px;
  border-radius: 6px;
  background: var(--bg-chrome);
  border: 1px solid var(--border-subtle);
}

.bs-helm-string-code {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-secondary);
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
  user-select: text;
}

.bs-helm-metrics {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 8px;
}

@media (max-width: 600px) {
  .bs-helm-metrics {
    grid-template-columns: 1fr;
  }
}

.bs-helm-metric-card {
  padding: 9px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  display: flex;
  flex-direction: column;
  gap: 2px;
}

.bs-helm-metric-label {
  font-size: 10px;
  font-weight: 650;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-muted);
}

.bs-helm-metric-value {
  font-family: var(--font-mono);
  font-size: 13px;
  font-weight: 650;
  color: var(--ink-primary);
  user-select: text;
}

.bs-helm-esi-wrap {
  border: 1px solid var(--border-subtle);
  border-radius: 9px;
  background: var(--bg-panel);
  overflow: hidden;
}

.bs-helm-esi-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
}

.bs-helm-esi-table th,
.bs-helm-esi-table td {
  padding: 6px 10px;
  border-bottom: 1px solid var(--border-subtle);
}

.bs-helm-esi-table thead th {
  background: var(--bg-chrome);
  font-size: 10.5px;
  font-weight: 650;
  color: var(--ink-secondary);
  text-align: left;
}

.bs-helm-esi-table tbody tr:last-child td {
  border-bottom: none;
}

.bs-helm-esi-table .is-num {
  text-align: right;
  font-family: var(--font-mono);
  user-select: text;
}

.bs-helm-pol {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 650;
  padding: 1px 6px;
  border-radius: 999px;
}

.bs-helm-pol.is-pos {
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-helm-pol.is-neg {
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-helm-copy-mini {
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  border-radius: 5px;
  padding: 2px 7px;
  font-size: 10px;
  font-weight: 550;
  cursor: pointer;
}

.bs-helm-copy-mini:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-helm-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
}

.bs-helm-footer-right {
  display: flex;
  align-items: center;
  gap: 7px;
  margin-left: auto;
}

.bs-helm-btn-disabled {
  opacity: 0.5;
  cursor: not-allowed;
}
`;

export const HelmBuilderModal: React.FC<HelmBuilderModalProps> = ({
  open,
  onClose,
  initialMode = "peptide",
  initialSequence = "Ac-RGD-NH2",
  initialCyclic = false,
  onInsert,
}) => {
  const titleId = useId();
  const seqInputId = useId();

  const [mode, setMode] = useState<HelmBuilderMode>(initialMode);
  const [sequence, setSequence] = useState(initialSequence);
  const [cyclic, setCyclic] = useState(initialCyclic);
  const [activePresetId, setActivePresetId] = useState<string | null>(null);
  const [copiedKey, setCopiedKey] = useState<string | null>(null);
  const [inserting, setInserting] = useState(false);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!inserting) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, inserting, onClose]);

  const analysis = useMemo(
    () => analyzeBiopolymerSequence(sequence, mode, cyclic),
    [sequence, mode, cyclic],
  );

  const activeModeMeta = useMemo(
    () => MODE_META.find((m) => m.id === mode) ?? MODE_META[0],
    [mode],
  );

  const handleModeSwitch = useCallback((nextMode: HelmBuilderMode) => {
    setMode(nextMode);
    setActivePresetId(null);
    setCyclic(false);
    if (nextMode === "peptide") setSequence("Ac-RGD-NH2");
    else if (nextMode === "dna") setSequence("5'-ATCGAT-3'");
    else if (nextMode === "rna") setSequence("5'-GCAUGC-3'");
    else setSequence("5'-mA*mG*C*U-3'");
  }, []);

  const applyPreset = useCallback((preset: HelmPresetSpec) => {
    setMode(preset.mode);
    setSequence(preset.sequence);
    setCyclic(preset.cyclic);
    setActivePresetId(preset.id);
  }, []);

  const copyText = useCallback(async (key: string, text: string) => {
    try {
      await navigator.clipboard?.writeText(text);
    } catch {
      // Clipboard may be unavailable in restricted sandboxes
    }
    setCopiedKey(key);
    window.setTimeout(() => {
      setCopiedKey((prev) => (prev === key ? null : prev));
    }, 1600);
  }, []);

  const handleInsert = useCallback(async () => {
    if (!analysis.ok || inserting) return;
    const payload: HelmBuilderInsertPayload = {
      ...analysis,
      rawInput: sequence.trim(),
    };
    if (!onInsert) {
      onClose();
      return;
    }
    setInserting(true);
    try {
      const result = await onInsert(payload);
      if (result !== false) {
        onClose();
      }
    } finally {
      setInserting(false);
    }
  }, [analysis, inserting, sequence, onInsert, onClose]);

  if (!open) return null;

  return (
    <div
      className="palette-backdrop bs-helm-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && !inserting) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-helm-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
      >
        <header className="bs-helm-head">
          <div className="bs-helm-head-left">
            <div className="bs-helm-title-row">
              <h2 id={titleId}>Biopolymer &amp; HELM Builder</h2>
              <span className="bs-helm-badge">HELM 1.0</span>
            </div>
            <p className="bs-helm-sub">
              Build peptides, DNA, RNA, and modified phosphorothioate oligonucleotides with live exact mass and multi-charge ESI m/z.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={inserting}
            onClick={() => {
              if (!inserting) onClose();
            }}
            aria-label="Close HELM builder modal"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-helm-body">
          {/* 1. Mode Switch */}
          <div className="bs-helm-mode-bar" role="radiogroup" aria-label="Biopolymer class">
            {MODE_META.map((item) => {
              const active = item.id === mode;
              return (
                <button
                  key={item.id}
                  type="button"
                  role="radio"
                  aria-checked={active}
                  className={`bs-helm-mode-btn ${active ? "is-active" : ""}`}
                  onClick={() => handleModeSwitch(item.id)}
                >
                  {item.label}
                </button>
              );
            })}
          </div>

          {/* 2. Quick Presets */}
          <div className="bs-helm-presets-row" aria-label="Quick presets">
            <span className="bs-helm-presets-label">Presets</span>
            {HELM_BUILDER_PRESETS.map((preset) => (
              <button
                key={preset.id}
                type="button"
                className={`bs-helm-preset-chip ${activePresetId === preset.id ? "is-active" : ""}`}
                onClick={() => applyPreset(preset)}
                title={preset.subtitle}
              >
                <span>{preset.label}</span>
              </button>
            ))}
          </div>

          {/* 3. Sequence Input + Cyclic Toggle */}
          <div className="bs-helm-input-row">
            <input
              id={seqInputId}
              type="text"
              className="bs-helm-input"
              value={sequence}
              onChange={(e) => {
                setSequence(e.target.value);
                setActivePresetId(null);
              }}
              placeholder={activeModeMeta?.placeholder}
              aria-label="Biopolymer sequence or HELM 1.0 string"
              spellCheck={false}
            />
            <button
              type="button"
              role="switch"
              aria-checked={analysis.cyclic}
              className={`bs-helm-cyclic-btn ${analysis.cyclic ? "is-on" : ""}`}
              onClick={() => {
                const nextCyclic = !analysis.cyclic;
                setCyclic(nextCyclic);
                if (nextCyclic) {
                  setSequence((prev) => {
                    let s = prev.trim();
                    if (/^(?:PEPTIDE|RNA|DNA)\d+\{/i.test(s)) return s;
                    if (mode === "peptide") {
                      const ld = s.lastIndexOf("-");
                      if (ld > 0 && parseCCapToken(s.slice(ld + 1))) {
                        s = s.slice(0, ld).trim();
                      }
                      const fd = s.indexOf("-");
                      if (fd > 0) {
                        const firstTok = s.slice(0, fd).trim();
                        const rest = s.slice(fd + 1).trim();
                        if (
                          parseTextNCap(firstTok) ||
                          (firstTok === "H" && startsWithThreeLetterResidue(rest))
                        ) {
                          s = rest;
                        }
                      }
                    } else {
                      s = s
                        .replace(/^5['′][-\s]?(?:PO4|po4|PO₄|po₄|p|P)[-\s]?/, "5'-")
                        .replace(/^(?:PO4|po4|PO₄|po₄)[-\s]?/, "")
                        .replace(/(?:-(?:PO4|po4|PO₄|po₄|p|P))(-3['′])?$/, "$1");
                    }
                    return s;
                  });
                } else {
                  setSequence((prev) => {
                    const trimmedPrev = prev.trim();
                    const unwrapped = stripCycloWrapper(trimmedPrev) ?? trimmedPrev;
                    return unwrapped.replace(
                      /\$((?:PEPTIDE|RNA|DNA)\d+,\s*(?:PEPTIDE|RNA|DNA)\d+,[^$]*)\$\$\$$/i,
                      () => "$$$$",
                    );
                  });
                }
                setActivePresetId(null);
              }}
              title="Toggle head-to-tail macrocyclization"
            >
              <span>{analysis.cyclic ? "●" : "○"}</span>
              <span>Cyclic</span>
            </button>
          </div>
          <div className="bs-helm-hint">{activeModeMeta?.hint}</div>

          {!analysis.ok && analysis.error && (
            <div className="bs-helm-error" role="alert">
              {analysis.error}
            </div>
          )}

          {/* 4. Live Monomer Chain & HELM 1.0 Preview */}
          {analysis.ok && (
            <>
              <div className="bs-helm-chain-box">
                <div className="bs-helm-chain-head">
                  <span>
                    {analysis.monomers.length} monomer{analysis.monomers.length === 1 ? "" : "s"} ·{" "}
                    {analysis.cyclic ? "Head-to-tail cyclic" : `${analysis.nCap} to ${analysis.cCap}`}
                  </span>
                  <span className="mono">{analysis.canonicalSequence}</span>
                </div>

                <div className="bs-helm-beads" aria-label="Parsed monomer chain">
                  {analysis.cyclic ? (
                    <span className="bs-helm-cap">cyclo(</span>
                  ) : (
                    <span className="bs-helm-cap">{analysis.nCap}</span>
                  )}
                  {analysis.monomers.map((m, idx) => (
                    <React.Fragment key={`${m.code}-${idx}`}>
                      <span className={`bs-helm-bead is-${m.kind}`}>{m.displayLabel}</span>
                      {m.linkageAfter && (
                        <span
                          className={`bs-helm-link ${m.linkageAfter === "ps" ? "is-ps" : ""}`}
                          title={
                            m.linkageAfter === "ps"
                              ? "Phosphorothioate linkage ([sP])"
                              : m.linkageAfter === "po"
                                ? "Phosphodiester linkage (P)"
                                : "Peptide amide bond"
                          }
                        >
                          {m.linkageAfter === "ps" ? "*" : "-"}
                        </span>
                      )}
                    </React.Fragment>
                  ))}
                  {analysis.cyclic ? (
                    <span className="bs-helm-cap">)</span>
                  ) : (
                    <span className="bs-helm-cap">{analysis.cCap}</span>
                  )}
                </div>

                <div className="bs-helm-string-bar">
                  <span className="bs-helm-string-code" title={analysis.helm}>
                    {analysis.helm}
                  </span>
                  <button
                    type="button"
                    className="bs-helm-copy-mini"
                    onClick={() => void copyText("helm", analysis.helm)}
                  >
                    {copiedKey === "helm" ? "Copied ✓" : "Copy HELM"}
                  </button>
                </div>
              </div>

              {/* 5. Neutral Formula & Exact / Average Mass */}
              <div className="bs-helm-metrics">
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Neutral Formula</span>
                  <span className="bs-helm-metric-value">{analysis.formulaFormatted}</span>
                </div>
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Monoisotopic MW</span>
                  <span className="bs-helm-metric-value">
                    {analysis.monoisotopicMw.toFixed(4)} Da
                  </span>
                </div>
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Average MW</span>
                  <span className="bs-helm-metric-value">
                    {analysis.averageMw.toFixed(2)} Da
                  </span>
                </div>
              </div>

              {/* 6. Multi-Charge ESI m/z Table */}
              <div className="bs-helm-esi-wrap">
                <table className="bs-helm-esi-table" aria-label="Multi-charge ESI m/z table">
                  <thead>
                    <tr>
                      <th>ESI Ion</th>
                      <th>Mode</th>
                      <th className="is-num">Monoisotopic m/z</th>
                      <th className="is-num">Average m/z</th>
                      <th className="is-num">Copy</th>
                    </tr>
                  </thead>
                  <tbody>
                    {analysis.esiIons.map((ion) => (
                      <tr key={ion.label}>
                        <td className="mono">{ion.label}</td>
                        <td>
                          <span
                            className={`bs-helm-pol ${ion.polarity === "positive" ? "is-pos" : "is-neg"}`}
                          >
                            {ion.polarity === "positive" ? "ESI+" : "ESI-"}
                          </span>
                        </td>
                        <td className="is-num">{ion.monoisotopicMz.toFixed(4)}</td>
                        <td className="is-num">{ion.averageMz.toFixed(2)}</td>
                        <td className="is-num">
                          <button
                            type="button"
                            className="bs-helm-copy-mini"
                            onClick={() =>
                              void copyText(ion.label, ion.monoisotopicMz.toFixed(4))
                            }
                          >
                            {copiedKey === ion.label ? "Copied" : "m/z"}
                          </button>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}
        </div>

        <footer className="bs-helm-footer">
          <button
            type="button"
            className="secondary-btn"
            disabled={inserting}
            onClick={() => {
              if (!inserting) onClose();
            }}
          >
            Cancel
          </button>
          <div className="bs-helm-footer-right">
            <button
              type="button"
              className={`primary-btn ${!analysis.ok || inserting ? "bs-helm-btn-disabled" : ""}`}
              disabled={!analysis.ok || inserting}
              onClick={() => void handleInsert()}
            >
              {inserting ? "Inserting..." : "Insert on Canvas"}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

import React, { useCallback, useMemo, useState } from "react";

export interface MarkdownChemProps {
  readonly content: string;
  readonly className?: string;
  readonly compact?: boolean;
  readonly onFocusAtom?: (atomId: string) => void;
  readonly onFocusPpm?: (ppm: number) => void;
  readonly onFocusCorrelation?: (text: string) => void;
  readonly onCopyCode?: (code: string, language?: string) => void;
}

const SUBSCRIPT_MAP: Readonly<Record<string, string>> = {
  "0": "₀",
  "1": "₁",
  "2": "₂",
  "3": "₃",
  "4": "₄",
  "5": "₅",
  "6": "₆",
  "7": "₇",
  "8": "₈",
  "9": "₉",
  "+": "₊",
  "-": "₋",
};

const SUPERSCRIPT_MAP: Readonly<Record<string, string>> = {
  "0": "⁰",
  "1": "¹",
  "2": "²",
  "3": "³",
  "4": "⁴",
  "5": "⁵",
  "6": "⁶",
  "7": "⁷",
  "8": "⁸",
  "9": "⁹",
  "+": "⁺",
  "-": "⁻",
};

function toSubscript(raw: string): string {
  let out = "";
  for (const ch of raw) {
    out += SUBSCRIPT_MAP[ch] ?? ch;
  }
  return out;
}

function toSuperscript(raw: string): string {
  let out = "";
  for (const ch of raw) {
    out += SUPERSCRIPT_MAP[ch] ?? ch;
  }
  return out;
}

const VALID_CHEM_UNITS = new Set<string>([
  "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
  "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
  "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
  "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
  "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
  "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
  "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
  "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
  "Pb", "Bi", "Th", "U", "D", "T",
  "Me", "Et", "Pr", "iPr", "Bu", "tBu", "nBu", "Ph", "Bn", "Bz",
  "Ac", "Tf", "Ts", "Ms", "Boc", "Fmoc", "Cbz", "OTf", "OAc",
  "OMe", "OEt", "TMS", "TBS", "TBDMS", "PMB", "pin", "Cy", "Ar",
]);

const HOMONUCLEAR_FORMULAS = new Set<string>([
  "H2", "D2", "N2", "O2", "O3", "Cl2", "Br2", "I2", "P4", "S8",
]);

const SINGLE_ATOMIC_IONS = new Set<string>([
  "H+", "Li+", "Na+", "K+", "Cs+", "Ag+", "Cu+", "Cu2+", "Mg2+", "Ca2+",
  "Ba2+", "Zn2+", "Fe2+", "Fe3+", "Al3+", "Pd2+", "Pt2+", "Ni2+", "Co2+",
  "Mn2+", "Cr3+", "F-", "Cl-", "Br-", "I-", "O2-", "S2-", "N3-",
]);

const ISOTOPE_RE =
  /(^|[\s([{/,:-])(1H|2H|3H|6Li|7Li|10B|11B|13C|14N|15N|17O|19F|23Na|27Al|29Si|31P|33S|35Cl|37Cl|77Se|79Br|81Br|119Sn|195Pt)(?=$|[\s)\]},.;:/{]|-(?![a-z]))/g;

const DEUTERATED_SOLVENT_RE =
  /\b(DMSO|MeOD|THF|DMF|DCM|MeCN|acetone|benzene|toluene|methanol|chloroform|pyridine|acetonitrile)-d([1-9][0-9]?)\b/gi;

const ESI_ADDUCT_RE = /\[([2-9]?M(?:[+-][^\]\s]{1,28})?)\]([1-9]?)([+-])/g;

const FORMULA_PART_RE =
  /^(?:tBu|nBu|iPr|TBDMS|Fmoc|TMS|TBS|Boc|Cbz|OTf|OAc|OMe|OEt|PMB|pin|Me|Et|Pr|Bu|Ph|Bn|Bz|Ac|Tf|Ts|Ms|Cy|[A-Z][a-z]?)([0-9]*)/;

function formatFormulaChunk(chunk: string): string | null {
  if (!chunk || chunk.length > 48) return null;

  if (SINGLE_ATOMIC_IONS.has(chunk)) {
    const m = /^([A-Za-z]+)([1-9]?)([+-])$/.exec(chunk);
    if (m) {
      const sym = m[1] ?? "";
      const mag = m[2] ?? "";
      const sign = m[3] ?? "";
      return `${sym}${toSuperscript(mag + sign)}`;
    }
  }

  let body = chunk;
  let chargeSuffix = "";
  const caretCharge = /\^\{?([1-9]?[+-])\}?$/.exec(body);
  if (caretCharge && caretCharge[1]) {
    chargeSuffix = toSuperscript(caretCharge[1]);
    body = body.slice(0, caretCharge.index);
  } else {
    const trailingSign = /^(.+?)([2-9]?)([+-])$/.exec(body);
    if (trailingSign && trailingSign[1] && trailingSign[3]) {
      const candidateBody = trailingSign[1];
      const mag = trailingSign[2] ?? "";
      const sign = trailingSign[3];
      if (/[A-Za-z0-9)]$/.test(candidateBody) && (candidateBody.length >= 2 || SINGLE_ATOMIC_IONS.has(chunk))) {
        chargeSuffix = toSuperscript(mag + sign);
        body = candidateBody;
      }
    }
  }

  if (HOMONUCLEAR_FORMULAS.has(body)) {
    const m = /^([A-Za-z]+)([0-9]+)$/.exec(body);
    if (m) {
      return `${m[1] ?? ""}${toSubscript(m[2] ?? "")}${chargeSuffix}`;
    }
  }

  let pos = 0;
  let unitCount = 0;
  let hasSubscriptDigit = false;
  let depth = 0;
  let out = "";

  while (pos < body.length) {
    const ch = body[pos];
    if (ch === "(") {
      depth += 1;
      out += "(";
      pos += 1;
      continue;
    }
    if (ch === ")") {
      if (depth === 0) return null;
      depth -= 1;
      out += ")";
      pos += 1;
      let digits = "";
      while (pos < body.length && /[0-9]/.test(body[pos] ?? "")) {
        digits += body[pos];
        pos += 1;
      }
      if (digits) {
        hasSubscriptDigit = true;
        out += toSubscript(digits);
      }
      continue;
    }

    const slice = body.slice(pos);
    const match = FORMULA_PART_RE.exec(slice);
    if (!match) return null;
    const matchedAll = match[0];
    const digits = match[1] ?? "";
    const sym = matchedAll.slice(0, matchedAll.length - digits.length);
    if (!VALID_CHEM_UNITS.has(sym)) return null;
    unitCount += 1;
    out += sym;
    if (digits) {
      hasSubscriptDigit = true;
      out += toSubscript(digits);
    }
    pos += matchedAll.length;
  }

  if (depth !== 0) return null;
  if (!hasSubscriptDigit && !chargeSuffix) return null;
  if (unitCount < 2 && !HOMONUCLEAR_FORMULAS.has(body) && !chargeSuffix) return null;
  if (unitCount === 1 && !HOMONUCLEAR_FORMULAS.has(body) && !SINGLE_ATOMIC_IONS.has(chunk)) {
    return null;
  }
  return out + chargeSuffix;
}

function formatFormulaToken(token: string): string {
  if (token.includes("·")) {
    const parts = token.split("·");
    let changed = false;
    const formatted = parts.map((part) => {
      const leadDigits = /^([1-9][0-9]?)(.+)$/.exec(part);
      if (leadDigits && leadDigits[1] && leadDigits[2]) {
        const sub = formatFormulaChunk(leadDigits[2]);
        if (sub) {
          changed = true;
          return `${leadDigits[1]}${sub}`;
        }
        return part;
      }
      const sub = formatFormulaChunk(part);
      if (sub) {
        changed = true;
        return sub;
      }
      return part;
    });
    return changed ? formatted.join("·") : token;
  }
  return formatFormulaChunk(token) ?? token;
}

/**
 * Formats chemical formulas, NMR isotopes, deuterated solvents, hybridization,
 * and ESI adducts into Unicode subscripts/superscripts without touching plain prose.
 */
export function formatChemTypography(text: string): string {
  if (!text) return "";

  // 1. ESI/MS adducts such as [M+H]+, [M+2H]2+, [M-2H]2-, [M+NH4]+, [M+H-H2O]+
  let result = text.replace(
    ESI_ADDUCT_RE,
    (_full, inner: string, chargeMag: string, sign: string) => {
      const formattedInner = inner.replace(
        /[A-Za-z][A-Za-z0-9()]*/g,
        (seg) => formatFormulaChunk(seg) ?? seg,
      );
      return `[${formattedInner}]${toSuperscript(`${chargeMag}${sign}`)}`;
    },
  );

  // 2. Deuterated solvent names (DMSO-d6, THF-d8, acetone-d6, MeOD-d4)
  result = result.replace(
    DEUTERATED_SOLVENT_RE,
    (_full, solvent: string, count: string) => `${solvent}-d${toSubscript(count)}`,
  );

  // 3. NMR / chemical isotope prefixes (1H NMR, 13C, 19F, 31P, 15N, 11B, 29Si)
  result = result.replace(
    ISOTOPE_RE,
    (_full, lead: string, iso: string) => {
      const split = /^([0-9]+)([A-Za-z]+)$/.exec(iso);
      if (!split) return `${lead}${iso}`;
      return `${lead}${toSuperscript(split[1] ?? "")}${split[2] ?? ""}`;
    },
  );

  // 4. Orbital hybridization (sp2, sp3)
  result = result.replace(/\bsp([23])\b/g, (_full, n: string) => `sp${toSuperscript(n)}`);

  // 5. Chemical formulas & ions (CDCl3, H2O, CH2Cl2, Pd(PPh3)4, BF3·OEt2, Fe3+)
  result = result.replace(
    /(^|[\s([{,;:])([A-Za-z][A-Za-z0-9()·^+-]*)(?=$|[\s)\]},.;:])/g,
    (_full, lead: string, token: string) => {
      if (!/[0-9+-]/.test(token)) return `${lead}${token}`;
      // Skip already-formatted isotopes or hyphenated identifiers like C-2 / H-5 / 1a
      if (token.includes("-") && !/[+-]$/.test(token) && !/\^[0-9]?[+-]$/.test(token)) {
        return `${lead}${token}`;
      }
      return `${lead}${formatFormulaToken(token)}`;
    },
  );

  return result;
}

/**
 * Strictly permits http and https URLs only; rejects all script, local-file, or data schemes.
 */
export function isSafeExternalUrl(rawUrl: string): boolean {
  const trimmed = rawUrl.trim();
  if (!trimmed || /[\u0000-\u001f\u007f]/.test(trimmed)) return false;
  if (!/^https?:\/\//i.test(trimmed)) return false;
  try {
    const parsed = new URL(trimmed);
    return parsed.protocol === "https:" || parsed.protocol === "http:";
  } catch {
    return false;
  }
}

interface InlineCallbacks {
  readonly onFocusAtom?: (atomId: string) => void;
  readonly onFocusPpm?: (ppm: number) => void;
  readonly onFocusCorrelation?: (text: string) => void;
}

const CORR_TAG_PATTERN =
  "HMBC|NOESY|ROESY|COSY|HSQC|HMQC|TOCSY|INADEQUATE|HSQC-TOCSY|corr(?:elation)?";

const INLINE_TOKEN_RE = new RegExp(
  [
    // 1. Inline code: `...`
    "`([^`\\n]+)`",
    // 2. Markdown link: [label](url)
    "\\[([^\\]\\n]+)\\]\\(([^)\\s]+)\\)",
    // 3. Atom citation: [a_4] or [atom:a_4]
    "\\[(?:atom:\\s*)(a_[A-Za-z0-9_-]+|[A-Za-z0-9_-]+)\\]|\\[(a_[A-Za-z0-9_-]+)\\]",
    // 4. Chemical shift citation: [δ 7.32] or [ppm:7.32]
    "\\[(?:ppm:\\s*|δ\\s*)([-+]?\\d+(?:\\.\\d+)?)(?:\\s*ppm)?\\]",
    // 5. 2D NMR correlation citation: [HMBC: H-5 -> C-2] / [NOESY: ...]
    `\\[(${CORR_TAG_PATTERN})\\s*:\\s*([^\\]\\n]+)\\]`,
    // 6. Bold: **...** or __...__
    "\\*\\*([^*\\n]+?)\\*\\*|__([^_\\n]+?)__",
    // 7. Strikethrough: ~~...~~
    "~~([^~\\n]+?)~~",
    // 8. Italic: *...* or _..._
    "(?<![\\w*])\\*([^*\\n]+?)\\*(?!\\*)|(?<![\\w_])_([^_\\n]+?)_(?!_)",
  ].join("|"),
  "gi",
);

function formatCorrelationArrows(text: string): string {
  return text.replace(/<->/g, "↔").replace(/->/g, "→");
}

function renderInline(
  text: string,
  callbacks: InlineCallbacks,
  keyPrefix: string,
  depth = 0,
): React.ReactNode[] {
  if (!text) return [];
  if (depth > 4) return [formatChemTypography(text)];

  const nodes: React.ReactNode[] = [];
  const regex = new RegExp(INLINE_TOKEN_RE.source, INLINE_TOKEN_RE.flags);
  let lastIndex = 0;
  let tokenIdx = 0;
  let match: RegExpExecArray | null;

  while ((match = regex.exec(text)) !== null) {
    if (match.index > lastIndex) {
      nodes.push(formatChemTypography(text.slice(lastIndex, match.index)));
    }

    const key = `${keyPrefix}-${tokenIdx++}`;
    const inlineCode = match[1];
    const linkLabel = match[2];
    const linkHref = match[3];
    const atomExplicit = match[4];
    const atomShort = match[5];
    const ppmStr = match[6];
    const corrTag = match[7];
    const corrBody = match[8];
    const boldStar = match[9];
    const boldUnder = match[10];
    const strikeText = match[11];
    const italicStar = match[12];
    const italicUnder = match[13];

    if (inlineCode !== undefined) {
      nodes.push(
        <code key={key} className="bs-md-inline-code">
          {inlineCode}
        </code>,
      );
    } else if (linkLabel !== undefined && linkHref !== undefined) {
      if (isSafeExternalUrl(linkHref)) {
        const safeHref = linkHref.trim();
        let normalizedHref = safeHref;
        let linkHost = safeHref;
        try {
          const parsedUrl = new URL(safeHref);
          normalizedHref = parsedUrl.href;
          linkHost = parsedUrl.host || parsedUrl.hostname || safeHref;
        } catch {
          linkHost = safeHref;
        }
        nodes.push(
          <a
            key={key}
            className="bs-md-link"
            href={normalizedHref}
            title={`${linkHost} (${normalizedHref})`}
            target="_blank"
            rel="noopener noreferrer"
          >
            {renderInline(linkLabel, callbacks, key, depth + 1)}
          </a>,
        );
      } else {
        // Blocked non-HTTP(S) protocol: render inert text only.
        nodes.push(
          <span key={key} className="bs-md-blocked-link" title="Unsafe URL blocked">
            {formatChemTypography(linkLabel)}
          </span>,
        );
      }
    } else if (atomExplicit !== undefined || atomShort !== undefined) {
      const atomId = (atomExplicit ?? atomShort ?? "").trim();
      const clickable = typeof callbacks.onFocusAtom === "function";
      nodes.push(
        <button
          key={key}
          type="button"
          className={`bs-md-pill bs-md-pill-atom ${clickable ? "is-interactive" : ""}`}
          disabled={!clickable}
          style={clickable ? undefined : { cursor: "default" }}
          onClick={() => callbacks.onFocusAtom?.(atomId)}
          title={clickable ? `Focus atom ${atomId} on canvas` : `Atom ${atomId}`}
          aria-label={`Focus atom ${atomId}`}
        >
          <span className="bs-md-pill-dot" aria-hidden="true" />
          <span className="bs-md-pill-code">{atomId}</span>
        </button>,
      );
    } else if (ppmStr !== undefined) {
      const ppmVal = Number(ppmStr);
      const clickable = typeof callbacks.onFocusPpm === "function";
      nodes.push(
        <button
          key={key}
          type="button"
          className={`bs-md-pill bs-md-pill-ppm ${clickable ? "is-interactive" : ""}`}
          disabled={!clickable}
          style={clickable ? undefined : { cursor: "default" }}
          onClick={() => {
            if (Number.isFinite(ppmVal)) {
              callbacks.onFocusPpm?.(ppmVal);
            }
          }}
          title={clickable ? `Jump to chemical shift δ ${ppmStr} ppm` : `Chemical shift δ ${ppmStr} ppm`}
          aria-label={`Focus chemical shift ${ppmStr} ppm`}
        >
          <span>δ {ppmStr}</span>
        </button>,
      );
    } else if (corrTag !== undefined && corrBody !== undefined) {
      const normalizedTag = corrTag.toUpperCase().startsWith("CORR") ? "CORR" : corrTag.toUpperCase();
      const cleanBody = corrBody.trim();
      const payload = `${normalizedTag}: ${cleanBody}`;
      const clickable = typeof callbacks.onFocusCorrelation === "function";
      nodes.push(
        <button
          key={key}
          type="button"
          className={`bs-md-pill bs-md-pill-corr ${clickable ? "is-interactive" : ""}`}
          disabled={!clickable}
          style={clickable ? undefined : { cursor: "default" }}
          onClick={() => callbacks.onFocusCorrelation?.(payload)}
          title={clickable ? `Inspect ${payload}` : payload}
          aria-label={`Focus ${payload}`}
        >
          <span className="bs-md-pill-tag">{normalizedTag}</span>
          <span className="bs-md-pill-body">
            {formatChemTypography(formatCorrelationArrows(cleanBody))}
          </span>
        </button>,
      );
    } else if (boldStar !== undefined || boldUnder !== undefined) {
      const inner = boldStar ?? boldUnder ?? "";
      nodes.push(
        <strong key={key} className="bs-md-strong">
          {renderInline(inner, callbacks, key, depth + 1)}
        </strong>,
      );
    } else if (strikeText !== undefined) {
      nodes.push(
        <del key={key} className="bs-md-del">
          {renderInline(strikeText, callbacks, key, depth + 1)}
        </del>,
      );
    } else if (italicStar !== undefined || italicUnder !== undefined) {
      const inner = italicStar ?? italicUnder ?? "";
      nodes.push(
        <em key={key} className="bs-md-em">
          {renderInline(inner, callbacks, key, depth + 1)}
        </em>,
      );
    }

    lastIndex = regex.lastIndex;
  }

  if (lastIndex < text.length) {
    nodes.push(formatChemTypography(text.slice(lastIndex)));
  }

  return nodes;
}

type TableAlign = "left" | "center" | "right";

type MarkdownBlock =
  | { readonly kind: "heading"; readonly level: 1 | 2 | 3 | 4 | 5 | 6; readonly text: string }
  | { readonly kind: "paragraph"; readonly text: string }
  | { readonly kind: "code"; readonly language: string; readonly code: string }
  | { readonly kind: "ul"; readonly items: readonly string[] }
  | { readonly kind: "ol"; readonly start: number; readonly items: readonly string[] }
  | { readonly kind: "blockquote"; readonly lines: readonly string[] }
  | { readonly kind: "hr" }
  | {
      readonly kind: "table";
      readonly headers: readonly string[];
      readonly alignments: readonly TableAlign[];
      readonly rows: readonly (readonly string[])[];
    };

function splitTableRow(line: string): string[] {
  let trimmed = line.trim();
  if (trimmed.startsWith("|")) trimmed = trimmed.slice(1);
  if (trimmed.endsWith("|")) trimmed = trimmed.slice(0, -1);
  const cells: string[] = [];
  let current = "";
  let inCode = false;
  for (let i = 0; i < trimmed.length; i++) {
    const ch = trimmed[i];
    if (ch === "\\" && i + 1 < trimmed.length && trimmed[i + 1] === "|") {
      current += "|";
      i += 1;
      continue;
    }
    if (ch === "`") {
      inCode = !inCode;
      current += ch;
      continue;
    }
    if (ch === "|" && !inCode) {
      cells.push(current.trim());
      current = "";
      continue;
    }
    current += ch;
  }
  cells.push(current.trim());
  return cells;
}

function parseTableSeparator(line: string): TableAlign[] | null {
  const trimmed = line.trim();
  if (!trimmed.includes("-") || !trimmed.includes("|")) return null;
  const cells = splitTableRow(trimmed);
  if (cells.length === 0) return null;
  const aligns: TableAlign[] = [];
  for (const cell of cells) {
    if (!/^:?-{2,}:?$/.test(cell)) return null;
    const left = cell.startsWith(":");
    const right = cell.endsWith(":");
    if (left && right) aligns.push("center");
    else if (right) aligns.push("right");
    else aligns.push("left");
  }
  return aligns;
}

function isBlockStarter(lines: readonly string[], index: number): boolean {
  const line = lines[index] ?? "";
  const trimmed = line.trim();
  if (!trimmed) return true;
  if (/^```/.test(trimmed)) return true;
  if (/^#{1,6}\s+/.test(trimmed)) return true;
  if (/^(?:---+|\*\*\*+|___+)$/.test(trimmed)) return true;
  if (/^>\s?/.test(trimmed)) return true;
  if (/^[-*+]\s+/.test(trimmed)) return true;
  if (/^\d+[.)]\s+/.test(trimmed)) return true;
  if (
    trimmed.includes("|") &&
    index + 1 < lines.length &&
    parseTableSeparator(lines[index + 1] ?? "") !== null
  ) {
    return true;
  }
  return false;
}

function parseMarkdownBlocks(source: string): MarkdownBlock[] {
  const normalized = source.replace(/\r\n?/g, "\n");
  const lines = normalized.split("\n");
  const blocks: MarkdownBlock[] = [];
  let i = 0;

  while (i < lines.length) {
    const rawLine = lines[i] ?? "";
    const trimmed = rawLine.trim();

    if (!trimmed) {
      i += 1;
      continue;
    }

    // Fenced code block
    const fenceMatch = /^```([A-Za-z0-9_+-]*)\s*$/.exec(trimmed);
    if (fenceMatch) {
      const language = fenceMatch[1] ?? "";
      const codeLines: string[] = [];
      i += 1;
      while (i < lines.length && !/^```\s*$/.test((lines[i] ?? "").trim())) {
        codeLines.push(lines[i] ?? "");
        i += 1;
      }
      if (i < lines.length) i += 1; // consume closing ```
      blocks.push({ kind: "code", language, code: codeLines.join("\n") });
      continue;
    }

    // Heading
    const headingMatch = /^(#{1,6})\s+(.+?)\s*#*$/.exec(trimmed);
    if (headingMatch && headingMatch[1] && headingMatch[2]) {
      const level = Math.min(6, Math.max(1, headingMatch[1].length)) as 1 | 2 | 3 | 4 | 5 | 6;
      blocks.push({ kind: "heading", level, text: headingMatch[2] });
      i += 1;
      continue;
    }

    // Horizontal rule
    if (/^(?:---+|\*\*\*+|___+)$/.test(trimmed)) {
      blocks.push({ kind: "hr" });
      i += 1;
      continue;
    }

    // Markdown table
    if (trimmed.includes("|") && i + 1 < lines.length) {
      const alignments = parseTableSeparator(lines[i + 1] ?? "");
      if (alignments !== null) {
        const headers = splitTableRow(rawLine);
        const rows: string[][] = [];
        i += 2;
        while (i < lines.length) {
          const rowLine = lines[i] ?? "";
          if (!rowLine.trim() || !rowLine.includes("|")) break;
          rows.push(splitTableRow(rowLine));
          i += 1;
        }
        blocks.push({ kind: "table", headers, alignments, rows });
        continue;
      }
    }

    // Blockquote
    if (/^>\s?/.test(trimmed)) {
      const quoteLines: string[] = [];
      while (i < lines.length && /^>\s?/.test((lines[i] ?? "").trim())) {
        quoteLines.push((lines[i] ?? "").trim().replace(/^>\s?/, ""));
        i += 1;
      }
      blocks.push({ kind: "blockquote", lines: quoteLines });
      continue;
    }

    // Unordered list
    if (/^[-*+]\s+/.test(trimmed)) {
      const items: string[] = [];
      while (i < lines.length) {
        const cur = (lines[i] ?? "").trim();
        const itemMatch = /^[-*+]\s+(.+)$/.exec(cur);
        if (itemMatch && itemMatch[1]) {
          items.push(itemMatch[1]);
          i += 1;
        } else if (cur && /^\s{2,}/.test(lines[i] ?? "") && items.length > 0) {
          items[items.length - 1] = `${items[items.length - 1] ?? ""} ${cur}`;
          i += 1;
        } else {
          break;
        }
      }
      blocks.push({ kind: "ul", items });
      continue;
    }

    // Ordered list
    const olStartMatch = /^(\d+)[.)]\s+(.+)$/.exec(trimmed);
    if (olStartMatch && olStartMatch[1] && olStartMatch[2]) {
      const start = Number.parseInt(olStartMatch[1], 10) || 1;
      const items: string[] = [olStartMatch[2]];
      i += 1;
      while (i < lines.length) {
        const cur = (lines[i] ?? "").trim();
        const itemMatch = /^\d+[.)]\s+(.+)$/.exec(cur);
        if (itemMatch && itemMatch[1]) {
          items.push(itemMatch[1]);
          i += 1;
        } else if (cur && /^\s{2,}/.test(lines[i] ?? "") && items.length > 0) {
          items[items.length - 1] = `${items[items.length - 1] ?? ""} ${cur}`;
          i += 1;
        } else {
          break;
        }
      }
      blocks.push({ kind: "ol", start, items });
      continue;
    }

    // Paragraph (coalesce contiguous lines that do not start another block)
    const paraLines: string[] = [rawLine.trim()];
    i += 1;
    while (i < lines.length && !isBlockStarter(lines, i)) {
      paraLines.push((lines[i] ?? "").trim());
      i += 1;
    }
    blocks.push({ kind: "paragraph", text: paraLines.join(" ") });
  }

  return blocks;
}

interface CodeBlockProps {
  readonly code: string;
  readonly language: string;
  readonly onCopy?: (code: string, language?: string) => void;
}

const CodeBlock: React.FC<CodeBlockProps> = ({ code, language, onCopy }) => {
  const [copied, setCopied] = useState(false);

  const handleCopy = useCallback(async () => {
    try {
      if (navigator.clipboard?.writeText) {
        await navigator.clipboard.writeText(code);
      }
      onCopy?.(code, language || undefined);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1800);
    } catch {
      onCopy?.(code, language || undefined);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1800);
    }
  }, [code, language, onCopy]);

  return (
    <div className="bs-md-code-wrap">
      <div className="bs-md-code-bar">
        <span className="bs-md-code-lang">{language || "text"}</span>
        <button
          type="button"
          className={`bs-md-copy-btn ${copied ? "is-copied" : ""}`}
          onClick={() => void handleCopy()}
          aria-label="Copy code block"
        >
          {copied ? "Copied ✓" : "Copy"}
        </button>
      </div>
      <pre className="bs-md-pre">
        <code>{code}</code>
      </pre>
    </div>
  );
};

const SCOPED_STYLES = `
.bs-md-root {
  color: var(--ink-primary);
  font-family: var(--font-ui);
  font-size: 12.5px;
  line-height: 1.55;
  user-select: text;
  word-break: break-word;
}

.bs-md-root.is-compact {
  font-size: 12px;
  line-height: 1.48;
}

.bs-md-root > :first-child {
  margin-top: 0;
}

.bs-md-root > :last-child {
  margin-bottom: 0;
}

.bs-md-h1,
.bs-md-h2,
.bs-md-h3,
.bs-md-h4,
.bs-md-h5,
.bs-md-h6 {
  margin: 12px 0 6px;
  font-weight: 650;
  color: var(--ink-primary);
  letter-spacing: -0.01em;
  line-height: 1.3;
}

.bs-md-h1 {
  font-size: 15.5px;
  padding-bottom: 4px;
  border-bottom: 1px solid var(--border-subtle);
}

.bs-md-h2 {
  font-size: 14px;
}

.bs-md-h3 {
  font-size: 13px;
}

.bs-md-h4,
.bs-md-h5,
.bs-md-h6 {
  font-size: 12px;
  color: var(--ink-secondary);
}

.bs-md-p {
  margin: 0 0 8px;
}

.bs-md-root.is-compact .bs-md-p {
  margin-bottom: 6px;
}

.bs-md-list {
  margin: 0 0 8px;
  padding-left: 18px;
  display: flex;
  flex-direction: column;
  gap: 3px;
}

.bs-md-list li::marker {
  color: var(--ink-muted);
}

.bs-md-quote {
  margin: 8px 0;
  padding: 6px 10px;
  border-left: 3px solid var(--accent);
  background: var(--bg-panel);
  border-radius: 0 6px 6px 0;
  color: var(--ink-secondary);
}

.bs-md-quote p {
  margin: 0 0 4px;
}

.bs-md-quote p:last-child {
  margin-bottom: 0;
}

.bs-md-hr {
  border: none;
  border-top: 1px solid var(--border-subtle);
  margin: 10px 0;
}

.bs-md-strong {
  font-weight: 650;
  color: var(--ink-primary);
}

.bs-md-em {
  font-style: italic;
}

.bs-md-del {
  color: var(--ink-muted);
  text-decoration: line-through;
}

.bs-md-inline-code {
  font-family: var(--font-mono);
  font-size: 11px;
  padding: 1px 5px;
  border-radius: 4px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
  color: var(--ink-primary);
}

.bs-md-link {
  color: var(--info-ink);
  text-decoration: underline;
  text-underline-offset: 2px;
}

.bs-md-link:hover {
  color: var(--selection);
}

.bs-md-blocked-link {
  color: var(--ink-muted);
  text-decoration: line-through;
}

.bs-md-code-wrap {
  margin: 8px 0;
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  background: var(--bg-panel);
  overflow: hidden;
}

.bs-md-code-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 4px 8px 4px 10px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-md-code-lang {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--ink-muted);
}

.bs-md-copy-btn {
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  border-radius: 5px;
  padding: 2px 7px;
  font-size: 10.5px;
  font-weight: 550;
  cursor: pointer;
  line-height: 1.25;
  transition: background 100ms ease, color 100ms ease, border-color 100ms ease;
}

.bs-md-copy-btn:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-md-copy-btn.is-copied {
  border-color: var(--ok);
  color: var(--ok);
}

.bs-md-pre {
  margin: 0;
  padding: 9px 11px;
  overflow-x: auto;
  font-family: var(--font-mono);
  font-size: 11px;
  line-height: 1.5;
  color: var(--ink-primary);
}

.bs-md-table-wrap {
  margin: 8px 0;
  overflow-x: auto;
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  background: var(--bg-panel);
}

.bs-md-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
}

.bs-md-table th,
.bs-md-table td {
  padding: 6px 9px;
  border-bottom: 1px solid var(--border-subtle);
  vertical-align: top;
}

.bs-md-table thead th {
  background: var(--bg-chrome);
  font-weight: 600;
  color: var(--ink-secondary);
  font-size: 11px;
  white-space: nowrap;
}

.bs-md-table tbody tr:last-child td {
  border-bottom: none;
}

.bs-md-table tbody tr:hover td {
  background: var(--bg-hover);
}

.bs-md-pill {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  vertical-align: baseline;
  padding: 1px 6px;
  margin: 0 1px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 10.5px;
  font-weight: 600;
  line-height: 1.35;
  cursor: pointer;
  transition: transform 90ms ease, background 100ms ease, border-color 100ms ease, box-shadow 100ms ease;
}

.bs-md-pill:hover {
  transform: translateY(-0.5px);
}

.bs-md-pill:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-md-pill-atom {
  border-color: rgba(var(--accent-rgb), 0.38);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-md-pill-atom:hover {
  border-color: var(--accent);
  background: var(--bg-active);
}

.bs-md-pill-dot {
  width: 5px;
  height: 5px;
  border-radius: 50%;
  background: var(--accent);
  flex-shrink: 0;
}

.bs-md-pill-ppm {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-md-pill-ppm:hover {
  border-color: var(--selection);
}

.bs-md-pill-corr {
  border-color: color-mix(in srgb, var(--ok) 38%, var(--border-strong));
  background: color-mix(in srgb, var(--ok) 11%, var(--bg-elevated));
  color: var(--ink-primary);
  padding-left: 3px;
}

.bs-md-pill-corr:hover {
  border-color: var(--ok);
}

.bs-md-pill-tag {
  padding: 0 5px;
  border-radius: 999px;
  background: color-mix(in srgb, var(--ok) 20%, transparent);
  color: var(--ok);
  font-size: 9.5px;
  font-weight: 700;
  letter-spacing: 0.03em;
}

.bs-md-pill-body {
  font-family: var(--font-ui);
  font-weight: 550;
  font-size: 10.5px;
}
`;

export const MarkdownChem: React.FC<MarkdownChemProps> = React.memo(
  ({
    content,
    className,
    compact = false,
    onFocusAtom,
    onFocusPpm,
    onFocusCorrelation,
    onCopyCode,
  }) => {
    const blocks = useMemo(() => parseMarkdownBlocks(content), [content]);
    const callbacks = useMemo<InlineCallbacks>(
      () => ({ onFocusAtom, onFocusPpm, onFocusCorrelation }),
      [onFocusAtom, onFocusPpm, onFocusCorrelation],
    );

    const renderHeading = (
      level: 1 | 2 | 3 | 4 | 5 | 6,
      text: string,
      key: string,
    ): React.ReactNode => {
      const children = renderInline(text, callbacks, key);
      switch (level) {
        case 1:
          return <h1 key={key} className="bs-md-h1">{children}</h1>;
        case 2:
          return <h2 key={key} className="bs-md-h2">{children}</h2>;
        case 3:
          return <h3 key={key} className="bs-md-h3">{children}</h3>;
        case 4:
          return <h4 key={key} className="bs-md-h4">{children}</h4>;
        case 5:
          return <h5 key={key} className="bs-md-h5">{children}</h5>;
        case 6:
          return <h6 key={key} className="bs-md-h6">{children}</h6>;
      }
    };

    const rootClass = [
      "bs-md-root",
      compact ? "is-compact" : "",
      className ?? "",
    ]
      .filter(Boolean)
      .join(" ");

    return (
      <div className={rootClass}>
        <style>{SCOPED_STYLES}</style>
        {blocks.map((block, idx) => {
          const key = `blk-${idx}`;
          switch (block.kind) {
            case "heading":
              return renderHeading(block.level, block.text, key);
            case "paragraph":
              return (
                <p key={key} className="bs-md-p">
                  {renderInline(block.text, callbacks, key)}
                </p>
              );
            case "code":
              return (
                <CodeBlock
                  key={key}
                  code={block.code}
                  language={block.language}
                  onCopy={onCopyCode}
                />
              );
            case "ul":
              return (
                <ul key={key} className="bs-md-list">
                  {block.items.map((item, j) => (
                    <li key={`${key}-li-${j}`}>
                      {renderInline(item, callbacks, `${key}-li-${j}`)}
                    </li>
                  ))}
                </ul>
              );
            case "ol":
              return (
                <ol key={key} start={block.start} className="bs-md-list">
                  {block.items.map((item, j) => (
                    <li key={`${key}-li-${j}`}>
                      {renderInline(item, callbacks, `${key}-li-${j}`)}
                    </li>
                  ))}
                </ol>
              );
            case "blockquote":
              return (
                <blockquote key={key} className="bs-md-quote">
                  {block.lines.map((line, j) => (
                    <p key={`${key}-q-${j}`}>
                      {renderInline(line, callbacks, `${key}-q-${j}`)}
                    </p>
                  ))}
                </blockquote>
              );
            case "hr":
              return <hr key={key} className="bs-md-hr" />;
            case "table": {
              const colCount = Math.max(block.headers.length, block.alignments.length);
              return (
                <div key={key} className="bs-md-table-wrap">
                  <table className="bs-md-table">
                    <thead>
                      <tr>
                        {Array.from({ length: colCount }, (_, c) => (
                          <th
                            key={`${key}-th-${c}`}
                            style={{ textAlign: block.alignments[c] ?? "left" }}
                          >
                            {renderInline(block.headers[c] ?? "", callbacks, `${key}-th-${c}`)}
                          </th>
                        ))}
                      </tr>
                    </thead>
                    <tbody>
                      {block.rows.map((row, r) => (
                        <tr key={`${key}-tr-${r}`}>
                          {Array.from({ length: colCount }, (_, c) => (
                            <td
                              key={`${key}-td-${r}-${c}`}
                              style={{ textAlign: block.alignments[c] ?? "left" }}
                            >
                              {renderInline(row[c] ?? "", callbacks, `${key}-td-${r}-${c}`)}
                            </td>
                          ))}
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              );
            }
          }
        })}
      </div>
    );
  },
);

MarkdownChem.displayName = "MarkdownChem";

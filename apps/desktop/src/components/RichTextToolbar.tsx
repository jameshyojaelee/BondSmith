import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";

/**
 * Compact, accessible rich-text formatting toolbar for BondSmith reaction annotations,
 * callout labels, and text boxes.
 *
 * Uses BondSmith's exact inline markup grammar (`crates/chem-model/src/scheme.rs`):
 * - Bold:        `**text**`
 * - Italic:      `*text*`
 * - Subscript:   `_{text}`
 * - Superscript: `^{text}`
 * - Inline ink:  `{#rrggbb|text}`
 */

export interface TextSelectionRange {
  readonly start: number;
  readonly end: number;
}

export interface MarkupEditResult {
  readonly value: string;
  readonly selectionStart: number;
  readonly selectionEnd: number;
}

export type RichTextFormatKind = "bold" | "italic" | "sub" | "super";

export type RichTextFontFamily =
  | "Arimo"
  | "Inter"
  | "STIX Two Text"
  | "STIX Two Math"
  | "JetBrains Mono";

export interface RichTextFontOption {
  readonly id: RichTextFontFamily;
  readonly label: string;
  readonly cssFamily: string;
}

export interface ChemSymbolEntry {
  readonly token: string;
  readonly label: string;
  readonly group: "greek" | "reaction" | "unit";
}

export interface RichTextColorSwatch {
  readonly hex: string;
  readonly name: string;
  readonly group: "publication" | "okabe_ito";
}

export interface ActiveMarkupFormats {
  readonly bold: boolean;
  readonly italic: boolean;
  readonly sub: boolean;
  readonly super: boolean;
  readonly color: string | null;
}

/** Bundled permissive fonts from `tokens.css` only. */
export const RICH_TEXT_FONTS: readonly RichTextFontOption[] = [
  { id: "Arimo", label: "Arimo (Sans)", cssFamily: '"Arimo", sans-serif' },
  { id: "STIX Two Text", label: "STIX Two (Serif)", cssFamily: '"STIX Two Text", serif' },
  { id: "STIX Two Math", label: "STIX Two Math", cssFamily: '"STIX Two Math", serif' },
  { id: "Inter", label: "Inter (UI)", cssFamily: '"Inter", sans-serif' },
  { id: "JetBrains Mono", label: "JetBrains Mono", cssFamily: '"JetBrains Mono", monospace' },
];

export const RICH_TEXT_FONT_SIZES: readonly number[] = [7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 24];

export const CHEM_SYMBOLS: readonly ChemSymbolEntry[] = [
  // Greek letters
  { token: "α", label: "Alpha (stereochemistry / position)", group: "greek" },
  { token: "β", label: "Beta (stereochemistry / position)", group: "greek" },
  { token: "γ", label: "Gamma (position)", group: "greek" },
  { token: "δ", label: "Delta (NMR chemical shift)", group: "greek" },
  { token: "Δ", label: "Capital Delta (heat / reflux)", group: "greek" },
  { token: "λ", label: "Lambda (wavelength)", group: "greek" },
  { token: "μ", label: "Mu (micro / bridging ligand)", group: "greek" },
  { token: "π", label: "Pi (pi orbital / stacking)", group: "greek" },
  // Reaction & condition symbols
  { token: "→", label: "Reaction arrow", group: "reaction" },
  { token: "⇌", label: "Equilibrium arrows", group: "reaction" },
  { token: "↑", label: "Gas evolved", group: "reaction" },
  { token: "↓", label: "Precipitate formed", group: "reaction" },
  { token: "hν", label: "Photolysis (h nu)", group: "reaction" },
  { token: "≡", label: "Triple bond / identical to", group: "reaction" },
  // Units & punctuation
  { token: "°", label: "Degree symbol", group: "unit" },
  { token: "±", label: "Plus-minus", group: "unit" },
  { token: "Å", label: "Angstrom", group: "unit" },
  { token: "·", label: "Radical / hydrate middle dot", group: "unit" },
];

/** Classic publication colors + Okabe-Ito colorblind-safe palette (`""` = default ink). */
export const RICH_TEXT_COLOR_SWATCHES: readonly RichTextColorSwatch[] = [
  // Classic publication swatches (matching SchemeStylePanel)
  { hex: "", name: "Default Ink", group: "publication" },
  { hex: "#c81e32", name: "Crimson", group: "publication" },
  { hex: "#2563eb", name: "Cobalt", group: "publication" },
  { hex: "#7c3aed", name: "Purple", group: "publication" },
  { hex: "#0f766e", name: "Teal", group: "publication" },
  { hex: "#10b981", name: "Mint", group: "publication" },
  { hex: "#d97706", name: "Amber", group: "publication" },
  // Okabe-Ito colorblind-safe palette
  { hex: "#0072B2", name: "Okabe-Ito Navy", group: "okabe_ito" },
  { hex: "#56B4E9", name: "Okabe-Ito Sky", group: "okabe_ito" },
  { hex: "#009E73", name: "Okabe-Ito Bluish Green", group: "okabe_ito" },
  { hex: "#D55E00", name: "Okabe-Ito Vermilion", group: "okabe_ito" },
  { hex: "#E69F00", name: "Okabe-Ito Orange", group: "okabe_ito" },
  { hex: "#CC79A7", name: "Okabe-Ito Reddish Purple", group: "okabe_ito" },
];

// ---------------------------------------------------------------------------------------------
// Pure cursor-range-aware markup helpers (for Wave 2 wiring in SchemeStylePanel)
// ---------------------------------------------------------------------------------------------

function clampRange(value: string, range: TextSelectionRange): { start: number; end: number } {
  const len = value.length;
  const rawStart = Number.isFinite(range.start) ? Math.trunc(range.start) : len;
  const rawEnd = Number.isFinite(range.end) ? Math.trunc(range.end) : rawStart;
  const a = Math.max(0, Math.min(len, rawStart));
  const b = Math.max(0, Math.min(len, rawEnd));
  return a <= b ? { start: a, end: b } : { start: b, end: a };
}

function isExactItalicDelimiter(str: string, idx: number): boolean {
  if (str[idx] !== "*") return false;
  const prev = idx > 0 ? str[idx - 1] : "";
  const next = idx + 1 < str.length ? str[idx + 1] : "";
  // Single `*` (not `**`), or outer/inner edge of `***` (bold+italic).
  if (prev !== "*" && next !== "*") return true;
  const isTripleStart = prev !== "*" && str.slice(idx, idx + 3) === "***" && str[idx + 3] !== "*";
  const isTripleEnd = next !== "*" && idx >= 2 && str.slice(idx - 2, idx + 1) === "***" && str[idx - 3] !== "*";
  return isTripleStart || isTripleEnd;
}

function matchesAroundDelimiter(
  value: string,
  start: number,
  end: number,
  open: string,
  close: string,
): boolean {
  if (start < open.length || end + close.length > value.length) return false;
  if (value.slice(start - open.length, start) !== open) return false;
  if (value.slice(end, end + close.length) !== close) return false;
  if (open === "*" && close === "*") {
    return isExactItalicDelimiter(value, start - 1) && isExactItalicDelimiter(value, end);
  }
  return true;
}

function matchesInsideDelimiter(selected: string, open: string, close: string): boolean {
  if (selected.length < open.length + close.length) return false;
  if (!selected.startsWith(open) || !selected.endsWith(close)) return false;
  if (open === "*" && close === "*") {
    return isExactItalicDelimiter(selected, 0) && isExactItalicDelimiter(selected, selected.length - 1);
  }
  return true;
}

/**
 * Wraps or toggles `openDelimiter ... closeDelimiter` around `range` in `value`.
 *
 * - If the selection is already wrapped (inside or immediately outside), cleanly unwraps it.
 * - If the selection is collapsed, inserts `openDelimiter + placeholder + closeDelimiter`
 *   and places the cursor inside so the user can type immediately.
 */
export function applyMarkupWrap(
  value: string,
  range: TextSelectionRange,
  openDelimiter: string,
  closeDelimiter: string = openDelimiter,
  placeholder = "",
): MarkupEditResult {
  const { start, end } = clampRange(value, range);
  const selected = value.slice(start, end);

  // Case 1: delimiters sit immediately outside the selection -> unwrap
  if (matchesAroundDelimiter(value, start, end, openDelimiter, closeDelimiter)) {
    const nextValue =
      value.slice(0, start - openDelimiter.length) +
      selected +
      value.slice(end + closeDelimiter.length);
    const nextStart = start - openDelimiter.length;
    return {
      value: nextValue,
      selectionStart: nextStart,
      selectionEnd: nextStart + selected.length,
    };
  }

  // Case 2: selection itself starts/ends with the delimiters -> unwrap
  if (selected.length > 0 && matchesInsideDelimiter(selected, openDelimiter, closeDelimiter)) {
    const inner = selected.slice(openDelimiter.length, selected.length - closeDelimiter.length);
    const nextValue = value.slice(0, start) + inner + value.slice(end);
    return {
      value: nextValue,
      selectionStart: start,
      selectionEnd: start + inner.length,
    };
  }

  // Case 3: wrap selection (or insert pair with optional placeholder at caret)
  const body = selected.length > 0 ? selected : placeholder;
  const nextValue = value.slice(0, start) + openDelimiter + body + closeDelimiter + value.slice(end);
  const innerStart = start + openDelimiter.length;
  return {
    value: nextValue,
    selectionStart: innerStart,
    selectionEnd: innerStart + body.length,
  };
}

/**
 * Inserts a literal symbol or markup token at `range` (replacing any selection)
 * and advances the caret to the end of the inserted token.
 */
export function insertMarkupToken(
  value: string,
  range: TextSelectionRange,
  token: string,
): MarkupEditResult {
  const { start, end } = clampRange(value, range);
  const nextValue = value.slice(0, start) + token + value.slice(end);
  const caret = start + token.length;
  return {
    value: nextValue,
    selectionStart: caret,
    selectionEnd: caret,
  };
}

/** Convenience wrapper mapping semantic format kinds to BondSmith markup delimiters. */
export function applyMarkupFormat(
  value: string,
  range: TextSelectionRange,
  kind: RichTextFormatKind,
): MarkupEditResult {
  switch (kind) {
    case "bold":
      return applyMarkupWrap(value, range, "**", "**");
    case "italic":
      return applyMarkupWrap(value, range, "*", "*");
    case "sub":
      return applyMarkupWrap(value, range, "_{", "}");
    case "super":
      return applyMarkupWrap(value, range, "^{", "}");
  }
}

const COLOR_SPAN_RE = /^\{(#[0-9a-fA-F]{3}(?:[0-9a-fA-F]{3})?(?:[0-9a-fA-F]{2})?)\|([\s\S]*)\}$/;
const COLOR_OPEN_BEFORE_RE = /\{(#[0-9a-fA-F]{3}(?:[0-9a-fA-F]{3})?(?:[0-9a-fA-F]{2})?)\|$/;

/** Verifies balanced `{` / `}` depth across inner text so adjacent spans never merge as one. */
function hasBalancedBraces(text: string): boolean {
  let depth = 0;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (ch === "{") depth += 1;
    else if (ch === "}") {
      depth -= 1;
      if (depth < 0) return false;
    }
  }
  return depth === 0;
}

/**
 * Applies or updates an inline BondSmith color span `{#rrggbb|text}` over `range`.
 * Passing `""` removes an enclosing inline color span when present.
 */
export function applyMarkupColor(
  value: string,
  range: TextSelectionRange,
  hex: string,
): MarkupEditResult {
  const { start, end } = clampRange(value, range);
  const before = value.slice(0, start);
  const selected = value.slice(start, end);
  const after = value.slice(end);
  const cleanHex = hex.trim();

  // Enclosing `{#old|` right before start and `}` right after end
  const beforeMatch = COLOR_OPEN_BEFORE_RE.exec(before);
  if (beforeMatch && after.startsWith("}")) {
    const openLen = beforeMatch[0].length;
    if (!cleanHex) {
      const nextValue = before.slice(0, before.length - openLen) + selected + after.slice(1);
      const nextStart = start - openLen;
      return { value: nextValue, selectionStart: nextStart, selectionEnd: nextStart + selected.length };
    }
    const replacementOpen = `{${cleanHex}|`;
    const nextValue =
      before.slice(0, before.length - openLen) + replacementOpen + selected + after;
    const nextStart = start - openLen + replacementOpen.length;
    return { value: nextValue, selectionStart: nextStart, selectionEnd: nextStart + selected.length };
  }

  // Selection itself is a single `{#old|inner}` span
  const insideMatch = COLOR_SPAN_RE.exec(selected);
  if (insideMatch && hasBalancedBraces(insideMatch[2] ?? "")) {
    const inner = insideMatch[2] ?? "";
    if (!cleanHex) {
      const nextValue = before + inner + after;
      return { value: nextValue, selectionStart: start, selectionEnd: start + inner.length };
    }
    const prefix = `{${cleanHex}|`;
    const nextValue = before + prefix + inner + "}" + after;
    return {
      value: nextValue,
      selectionStart: start + prefix.length,
      selectionEnd: start + prefix.length + inner.length,
    };
  }

  if (!cleanHex) {
    return { value, selectionStart: start, selectionEnd: end };
  }

  const prefix = `{${cleanHex}|`;
  const nextValue = before + prefix + selected + "}" + after;
  const innerStart = start + prefix.length;
  return {
    value: nextValue,
    selectionStart: innerStart,
    selectionEnd: innerStart + selected.length,
  };
}

/** Detects whether the current cursor/selection lies inside active formatting delimiters. */
export function detectActiveFormats(
  value: string,
  range: TextSelectionRange,
): ActiveMarkupFormats {
  const { start, end } = clampRange(value, range);
  const before = value.slice(0, start);
  const selected = value.slice(start, end);
  const after = value.slice(end);

  const bold =
    matchesAroundDelimiter(value, start, end, "**", "**") ||
    matchesInsideDelimiter(selected, "**", "**");
  const italic =
    matchesAroundDelimiter(value, start, end, "*", "*") ||
    matchesInsideDelimiter(selected, "*", "*");
  const sub =
    matchesAroundDelimiter(value, start, end, "_{", "}") ||
    matchesInsideDelimiter(selected, "_{", "}");
  const sup =
    matchesAroundDelimiter(value, start, end, "^{", "}") ||
    matchesInsideDelimiter(selected, "^{", "}");

  let color: string | null = null;
  const beforeColor = COLOR_OPEN_BEFORE_RE.exec(before);
  if (beforeColor && after.startsWith("}")) {
    color = beforeColor[1] ?? null;
  } else {
    const insideColor = COLOR_SPAN_RE.exec(selected);
    if (insideColor && hasBalancedBraces(insideColor[2] ?? "")) color = insideColor[1] ?? null;
  }

  return { bold, italic, sub, super: sup, color };
}

// ---------------------------------------------------------------------------------------------
// Component
// ---------------------------------------------------------------------------------------------

export interface RichTextToolbarProps {
  /** Controlled markup value (e.g., from SchemeStylePanel's MarkupField). */
  readonly value: string;
  /** Called with the new markup string and updated selection range. */
  readonly onChange: (nextValue: string, nextRange?: TextSelectionRange) => void;
  /** Optional ref to the target input/textarea for live selection reading and cursor restoration. */
  readonly inputRef?: React.RefObject<HTMLInputElement | HTMLTextAreaElement | null>;
  /** Controlled selection fallback when `inputRef` is absent or unfocused. */
  readonly selection?: TextSelectionRange | null;
  readonly fontFamily?: RichTextFontFamily;
  readonly onFontFamilyChange?: (fontFamily: RichTextFontFamily) => void;
  readonly fontSizePt?: number;
  readonly onFontSizeChange?: (fontSizePt: number) => void;
  /** Active ink color (`""` = default ink). */
  readonly color?: string;
  /**
   * Controls swatch click behavior:
   * - `"auto"` (default): wraps selected text in `{#hex|...}` when selection is non-empty;
   *   otherwise calls `onColorChange(hex)` when supplied, or inserts `{#hex|}` at caret.
   * - `"inline"`: always inserts/updates `{#hex|...}` markup.
   * - `"block"`: always calls `onColorChange(hex)`.
   */
  readonly colorMode?: "auto" | "inline" | "block";
  readonly onColorChange?: (hex: string) => void;
  /** Show font family & font size controls (default: true). */
  readonly showTypographyControls?: boolean;
  /** Render color swatches inline in addition to the popover (default: false). */
  readonly inlineSwatches?: boolean;
  readonly disabled?: boolean;
  readonly compact?: boolean;
  readonly className?: string;
  readonly ariaLabel?: string;
}

const SCOPED_STYLES = `
.bs-rtt-root {
  display: flex;
  flex-direction: column;
  gap: 5px;
  padding: 5px 6px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-family: var(--font-ui);
  position: relative;
}

.bs-rtt-root.is-compact {
  padding: 4px 5px;
  gap: 4px;
}

.bs-rtt-root.is-disabled {
  opacity: 0.55;
  pointer-events: none;
}

.bs-rtt-row {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 3px;
}

.bs-rtt-sep {
  width: 1px;
  height: 16px;
  margin: 0 2px;
  background: var(--border-subtle);
  flex-shrink: 0;
}

.bs-rtt-btn {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  gap: 3px;
  min-width: 24px;
  height: 24px;
  padding: 0 6px;
  border-radius: 5px;
  border: 1px solid transparent;
  background: transparent;
  color: var(--ink-primary);
  font-size: 11.5px;
  font-weight: 550;
  line-height: 1;
  cursor: pointer;
  transition: background 100ms ease, border-color 100ms ease, color 100ms ease;
}

.bs-rtt-btn:hover {
  background: var(--bg-hover);
  border-color: var(--border-subtle);
}

.bs-rtt-btn:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-rtt-btn.is-active {
  background: var(--bg-active);
  border-color: rgba(var(--accent-rgb), 0.45);
  color: var(--accent-ink);
}

.bs-rtt-btn-bold {
  font-weight: 750;
}

.bs-rtt-btn-italic {
  font-style: italic;
  font-family: "STIX Two Text", Georgia, serif;
  font-size: 13px;
}

.bs-rtt-btn-script {
  font-size: 11px;
}

.bs-rtt-btn-script sub,
.bs-rtt-btn-script sup {
  font-size: 8.5px;
  line-height: 0;
}

.bs-rtt-chevron {
  font-size: 8px;
  color: var(--ink-muted);
  margin-left: 1px;
}

.bs-rtt-color-dot {
  width: 11px;
  height: 11px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  display: inline-block;
  flex-shrink: 0;
}

.bs-rtt-color-dot.is-default {
  background: linear-gradient(135deg, var(--ink-primary) 0 50%, var(--bg-elevated) 50% 100%);
}

.bs-rtt-select {
  height: 24px;
  padding: 0 5px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11px;
  outline: none;
  cursor: pointer;
  min-width: 0;
}

.bs-rtt-select:hover {
  border-color: var(--border-strong);
}

.bs-rtt-select:focus-visible {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-rtt-font-select {
  flex: 1 1 112px;
  max-width: 150px;
}

.bs-rtt-size-select {
  width: 58px;
  font-family: var(--font-mono);
}

.bs-rtt-anchor {
  position: relative;
  display: inline-flex;
}

.bs-rtt-popover {
  position: absolute;
  top: calc(100% + 5px);
  left: 0;
  z-index: 20;
  min-width: 224px;
  max-width: min(272px, 86vw);
  padding: 8px;
  border-radius: 9px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  box-shadow: 0 12px 28px rgba(var(--shadow-rgb), 0.2);
  display: flex;
  flex-direction: column;
  gap: 7px;
}

.bs-rtt-popover.is-right {
  left: auto;
  right: 0;
}

.bs-rtt-pop-label {
  font-size: 9.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-muted);
}

.bs-rtt-symbol-grid {
  display: grid;
  grid-template-columns: repeat(6, minmax(0, 1fr));
  gap: 3px;
}

.bs-rtt-symbol-btn {
  height: 26px;
  padding: 0 2px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-family: "STIX Two Text", var(--font-chem);
  font-size: 13px;
  line-height: 1;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  cursor: pointer;
  transition: background 90ms ease, border-color 90ms ease, color 90ms ease;
}

.bs-rtt-symbol-btn:hover {
  background: var(--bg-hover);
  border-color: var(--accent);
  color: var(--accent-ink);
}

.bs-rtt-symbol-btn:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-rtt-swatch-grid {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
  align-items: center;
}

.bs-rtt-swatch {
  width: 19px;
  height: 19px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  padding: 0;
  cursor: pointer;
  transition: transform 90ms ease, box-shadow 90ms ease;
}

.bs-rtt-swatch:hover {
  transform: scale(1.1);
}

.bs-rtt-swatch:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 2px;
}

.bs-rtt-swatch.is-default {
  background: linear-gradient(135deg, var(--ink-primary) 0 50%, var(--bg-elevated) 50% 100%);
}

.bs-rtt-swatch.is-active {
  box-shadow: 0 0 0 2px var(--bg-elevated), 0 0 0 3.5px var(--accent);
}

.bs-rtt-inline-swatches {
  display: flex;
  flex-direction: column;
  gap: 4px;
  padding-top: 4px;
  border-top: 1px solid var(--border-subtle);
}
`;

export const RichTextToolbar: React.FC<RichTextToolbarProps> = ({
  value,
  onChange,
  inputRef,
  selection,
  fontFamily,
  onFontFamilyChange,
  fontSizePt,
  onFontSizeChange,
  color = "",
  colorMode = "auto",
  onColorChange,
  showTypographyControls = true,
  inlineSwatches = false,
  disabled = false,
  compact = false,
  className,
  ariaLabel = "Rich text formatting toolbar",
}) => {
  const [openPopover, setOpenPopover] = useState<"symbols" | "colors" | null>(null);
  const [localFontFamily, setLocalFontFamily] = useState<RichTextFontFamily>("Arimo");
  const [localFontSizePt, setLocalFontSizePt] = useState<number>(10);
  const resolvedFontFamily = fontFamily ?? localFontFamily;
  const resolvedFontSizePt = fontSizePt ?? localFontSizePt;
  const rootRef = useRef<HTMLDivElement | null>(null);
  const symbolTriggerRef = useRef<HTMLButtonElement | null>(null);
  const colorTriggerRef = useRef<HTMLButtonElement | null>(null);
  const symbolPopoverId = useId();
  const colorPopoverId = useId();

  const readCurrentRange = useCallback((): TextSelectionRange => {
    const el = inputRef?.current;
    if (el && el.selectionStart !== null && el.selectionEnd !== null) {
      return { start: el.selectionStart, end: el.selectionEnd };
    }
    if (selection) return selection;
    return { start: value.length, end: value.length };
  }, [inputRef, selection, value.length]);

  const restoreFocusAndRange = useCallback(
    (nextRange: TextSelectionRange) => {
      const el = inputRef?.current;
      if (!el) return;
      queueMicrotask(() => {
        if (document.activeElement !== el) el.focus();
        try {
          el.setSelectionRange(nextRange.start, nextRange.end);
        } catch {
          // Some non-text input types disallow setSelectionRange; ignore safely.
        }
      });
    },
    [inputRef],
  );

  const commitEdit = useCallback(
    (result: MarkupEditResult) => {
      const nextRange: TextSelectionRange = {
        start: result.selectionStart,
        end: result.selectionEnd,
      };
      onChange(result.value, nextRange);
      restoreFocusAndRange(nextRange);
    },
    [onChange, restoreFocusAndRange],
  );

  const handleFormat = useCallback(
    (kind: RichTextFormatKind) => {
      if (disabled) return;
      const range = readCurrentRange();
      commitEdit(applyMarkupFormat(value, range, kind));
    },
    [commitEdit, disabled, readCurrentRange, value],
  );

  const handleInsertSymbol = useCallback(
    (token: string) => {
      if (disabled) return;
      const range = readCurrentRange();
      commitEdit(insertMarkupToken(value, range, token));
      setOpenPopover(null);
    },
    [commitEdit, disabled, readCurrentRange, value],
  );

  const handleColorPick = useCallback(
    (hex: string) => {
      if (disabled) return;
      const range = readCurrentRange();
      const hasSelection = range.end > range.start;
      const shouldUseInline =
        colorMode === "inline" || (colorMode === "auto" && (hasSelection || !onColorChange));

      if (shouldUseInline) {
        commitEdit(applyMarkupColor(value, range, hex));
      } else {
        onColorChange?.(hex);
      }
      setOpenPopover(null);
    },
    [colorMode, commitEdit, disabled, onColorChange, readCurrentRange, value],
  );

  // Close popovers on outside pointer down or Escape (capture phase so Escape dismisses
  // the popover before focused input Escape handlers discard uncommitted drafts).
  useEffect(() => {
    if (!openPopover) return;
    const onDocPointerDown = (e: PointerEvent): void => {
      if (rootRef.current && !rootRef.current.contains(e.target as Node)) {
        setOpenPopover(null);
      }
    };
    const onDocKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        const prev = openPopover;
        setOpenPopover(null);
        if (prev === "symbols") symbolTriggerRef.current?.focus();
        else colorTriggerRef.current?.focus();
      }
    };
    document.addEventListener("pointerdown", onDocPointerDown);
    document.addEventListener("keydown", onDocKeyDown, true);
    return () => {
      document.removeEventListener("pointerdown", onDocPointerDown);
      document.removeEventListener("keydown", onDocKeyDown, true);
    };
  }, [openPopover]);

  const activeRange = useMemo<TextSelectionRange>(() => {
    if (selection) return selection;
    return { start: value.length, end: value.length };
  }, [selection, value.length]);

  const activeFormats = useMemo(
    () => detectActiveFormats(value, activeRange),
    [value, activeRange],
  );

  const activeColor = (activeFormats.color ?? color ?? "").toLowerCase();

  const greekSymbols = useMemo(() => CHEM_SYMBOLS.filter((s) => s.group === "greek"), []);
  const reactionSymbols = useMemo(() => CHEM_SYMBOLS.filter((s) => s.group === "reaction"), []);
  const unitSymbols = useMemo(() => CHEM_SYMBOLS.filter((s) => s.group === "unit"), []);
  const publicationSwatches = useMemo(
    () => RICH_TEXT_COLOR_SWATCHES.filter((s) => s.group === "publication"),
    [],
  );
  const okabeItoSwatches = useMemo(
    () => RICH_TEXT_COLOR_SWATCHES.filter((s) => s.group === "okabe_ito"),
    [],
  );

  const keepInputFocus = (e: React.MouseEvent): void => {
    e.preventDefault();
  };

  const renderSwatchGroup = (
    label: string,
    swatches: readonly RichTextColorSwatch[],
  ): React.ReactNode => (
    <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
      <span className="bs-rtt-pop-label">{label}</span>
      <div className="bs-rtt-swatch-grid" role="group" aria-label={label}>
        {swatches.map((sw) => {
          const isActive = activeColor === sw.hex.toLowerCase();
          return (
            <button
              key={`${sw.group}-${sw.name}`}
              type="button"
              className={`bs-rtt-swatch ${sw.hex === "" ? "is-default" : ""} ${isActive ? "is-active" : ""}`}
              style={sw.hex ? { background: sw.hex } : undefined}
              title={sw.hex ? `${sw.name} (${sw.hex})` : sw.name}
              aria-label={sw.name}
              aria-pressed={isActive}
              onMouseDown={keepInputFocus}
              onClick={() => handleColorPick(sw.hex)}
            />
          );
        })}
      </div>
    </div>
  );

  return (
    <div
      ref={rootRef}
      className={`bs-rtt-root ${compact ? "is-compact" : ""} ${disabled ? "is-disabled" : ""} ${className ?? ""}`}
      role="toolbar"
      aria-label={ariaLabel}
    >
      <style>{SCOPED_STYLES}</style>

      {/* Row 1: Inline markup formatting + Greek/chemistry symbols + color swatch trigger */}
      <div className="bs-rtt-row">
        <button
          type="button"
          className={`bs-rtt-btn bs-rtt-btn-bold ${activeFormats.bold ? "is-active" : ""}`}
          aria-label="Bold"
          aria-pressed={activeFormats.bold}
          title="Bold (**text**)"
          disabled={disabled}
          onMouseDown={keepInputFocus}
          onClick={() => handleFormat("bold")}
        >
          B
        </button>
        <button
          type="button"
          className={`bs-rtt-btn bs-rtt-btn-italic ${activeFormats.italic ? "is-active" : ""}`}
          aria-label="Italic"
          aria-pressed={activeFormats.italic}
          title="Italic (*text*)"
          disabled={disabled}
          onMouseDown={keepInputFocus}
          onClick={() => handleFormat("italic")}
        >
          I
        </button>
        <button
          type="button"
          className={`bs-rtt-btn bs-rtt-btn-script ${activeFormats.sub ? "is-active" : ""}`}
          aria-label="Subscript"
          aria-pressed={activeFormats.sub}
          title="Subscript (_{text})"
          disabled={disabled}
          onMouseDown={keepInputFocus}
          onClick={() => handleFormat("sub")}
        >
          X<sub>2</sub>
        </button>
        <button
          type="button"
          className={`bs-rtt-btn bs-rtt-btn-script ${activeFormats.super ? "is-active" : ""}`}
          aria-label="Superscript"
          aria-pressed={activeFormats.super}
          title="Superscript (^{text})"
          disabled={disabled}
          onMouseDown={keepInputFocus}
          onClick={() => handleFormat("super")}
        >
          X<sup>2</sup>
        </button>

        <span className="bs-rtt-sep" aria-hidden="true" />

        {/* Greek & chemistry symbol popover */}
        <div className="bs-rtt-anchor">
          <button
            ref={symbolTriggerRef}
            type="button"
            className={`bs-rtt-btn ${openPopover === "symbols" ? "is-active" : ""}`}
            aria-label="Insert Greek or chemistry symbol"
            aria-haspopup="dialog"
            aria-expanded={openPopover === "symbols"}
            aria-controls={symbolPopoverId}
            title="Greek & chemistry symbols"
            disabled={disabled}
            onMouseDown={keepInputFocus}
            onClick={() => setOpenPopover((cur) => (cur === "symbols" ? null : "symbols"))}
          >
            <span>Ω</span>
            <span className="bs-rtt-chevron" aria-hidden="true">
              ▾
            </span>
          </button>

          {openPopover === "symbols" && (
            <div
              id={symbolPopoverId}
              className="bs-rtt-popover"
              role="dialog"
              aria-label="Greek and chemistry symbols"
            >
              <span className="bs-rtt-pop-label">Greek</span>
              <div className="bs-rtt-symbol-grid">
                {greekSymbols.map((sym) => (
                  <button
                    key={sym.token}
                    type="button"
                    className="bs-rtt-symbol-btn"
                    title={sym.label}
                    aria-label={`Insert ${sym.token} (${sym.label})`}
                    onMouseDown={keepInputFocus}
                    onClick={() => handleInsertSymbol(sym.token)}
                  >
                    {sym.token}
                  </button>
                ))}
              </div>

              <span className="bs-rtt-pop-label">Reactions &amp; Conditions</span>
              <div className="bs-rtt-symbol-grid">
                {reactionSymbols.map((sym) => (
                  <button
                    key={sym.token}
                    type="button"
                    className="bs-rtt-symbol-btn"
                    title={sym.label}
                    aria-label={`Insert ${sym.token} (${sym.label})`}
                    onMouseDown={keepInputFocus}
                    onClick={() => handleInsertSymbol(sym.token)}
                  >
                    {sym.token}
                  </button>
                ))}
              </div>

              <span className="bs-rtt-pop-label">Units &amp; Radicals</span>
              <div className="bs-rtt-symbol-grid">
                {unitSymbols.map((sym) => (
                  <button
                    key={sym.token}
                    type="button"
                    className="bs-rtt-symbol-btn"
                    title={sym.label}
                    aria-label={`Insert ${sym.token} (${sym.label})`}
                    onMouseDown={keepInputFocus}
                    onClick={() => handleInsertSymbol(sym.token)}
                  >
                    {sym.token}
                  </button>
                ))}
              </div>
            </div>
          )}
        </div>

        {/* Color swatch popover trigger */}
        <div className="bs-rtt-anchor">
          <button
            ref={colorTriggerRef}
            type="button"
            className={`bs-rtt-btn ${openPopover === "colors" ? "is-active" : ""}`}
            aria-label="Text color swatches"
            aria-haspopup="dialog"
            aria-expanded={openPopover === "colors"}
            aria-controls={colorPopoverId}
            title="Ink color (Okabe-Ito & publication palette)"
            disabled={disabled}
            onMouseDown={keepInputFocus}
            onClick={() => setOpenPopover((cur) => (cur === "colors" ? null : "colors"))}
          >
            <span
              className={`bs-rtt-color-dot ${activeColor === "" ? "is-default" : ""}`}
              style={activeColor ? { background: activeColor } : undefined}
              aria-hidden="true"
            />
            <span className="bs-rtt-chevron" aria-hidden="true">
              ▾
            </span>
          </button>

          {openPopover === "colors" && (
            <div
              id={colorPopoverId}
              className="bs-rtt-popover is-right"
              role="dialog"
              aria-label="Text color palette"
            >
              {renderSwatchGroup("Publication Colors", publicationSwatches)}
              {renderSwatchGroup("Okabe-Ito (Colorblind-Safe)", okabeItoSwatches)}
            </div>
          )}
        </div>
      </div>

      {/* Row 2: Font family (when wired) & size selector */}
      {showTypographyControls && (
        <div className="bs-rtt-row">
          {typeof onFontFamilyChange === "function" && (
            <select
              className="bs-rtt-select bs-rtt-font-select"
              aria-label="Font family"
              title="Font family"
              value={resolvedFontFamily}
              disabled={disabled}
              onChange={(e) => {
                const nextFont = e.target.value as RichTextFontFamily;
                if (fontFamily === undefined) setLocalFontFamily(nextFont);
                onFontFamilyChange(nextFont);
              }}
              onKeyDown={(e) => e.stopPropagation()}
            >
              {RICH_TEXT_FONTS.map((f) => (
                <option key={f.id} value={f.id}>
                  {f.label}
                </option>
              ))}
            </select>
          )}

          <select
            className="bs-rtt-select bs-rtt-size-select"
            aria-label="Font size in points"
            title="Font size (pt)"
            value={resolvedFontSizePt}
            disabled={disabled}
            onChange={(e) => {
              const nextSize = Number(e.target.value);
              if (Number.isFinite(nextSize) && nextSize > 0) {
                if (fontSizePt === undefined) setLocalFontSizePt(nextSize);
                onFontSizeChange?.(nextSize);
              }
            }}
            onKeyDown={(e) => e.stopPropagation()}
          >
            {RICH_TEXT_FONT_SIZES.includes(resolvedFontSizePt) ? null : (
              <option value={resolvedFontSizePt}>{resolvedFontSizePt} pt</option>
            )}
            {RICH_TEXT_FONT_SIZES.map((sz) => (
              <option key={sz} value={sz}>
                {sz} pt
              </option>
            ))}
          </select>
        </div>
      )}

      {/* Optional inline swatch tray */}
      {inlineSwatches && (
        <div className="bs-rtt-inline-swatches">
          {renderSwatchGroup("Publication", publicationSwatches)}
          {renderSwatchGroup("Okabe-Ito", okabeItoSwatches)}
        </div>
      )}
    </div>
  );
};

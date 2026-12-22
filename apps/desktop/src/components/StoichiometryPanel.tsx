import React, { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";

// ============================================================================
// Public DTO & Prop Interfaces
// ============================================================================

export type StoichRole = "reactant" | "reagent" | "catalyst" | "solvent" | "product";

export type ConcentrationUnit = "g_ml" | "molar";

export type StoichCopyFormat = "markdown" | "csv" | "tsv";

export interface StoichRowInputDto {
  readonly id: string;
  readonly role: StoichRole;
  readonly name: string;
  readonly formula: string;
  /** Molecular weight in g/mol (CIAAW 2021). */
  readonly mw: number;
  /** Molar equivalents relative to the limiting reagent. */
  readonly equivalents: number;
  /** Optional neat liquid density (g/mL). */
  readonly density_g_ml?: number | null;
  /** Optional solution molarity (mol/L, M). */
  readonly molarity_m?: number | null;
  /** Active input mode for the Density / M column. */
  readonly concentration_unit?: ConcentrationUnit;
  /** True when this row is designated as the limiting reagent. */
  readonly is_limiting: boolean;
  /** Reagent purity percentage (default 100). */
  readonly purity_pct: number;
  /** Optional SMILES or source component identifier from the reaction canvas. */
  readonly smiles?: string | null;
  readonly source_component_id?: string | null;
}

export interface StoichRowResultDto extends StoichRowInputDto {
  /** Calculated molar amount in mmol. */
  readonly mmol: number;
  /** Calculated mass in mg (purity-adjusted for starting materials; theoretical for products). */
  readonly mass_mg: number;
  /** Calculated volume in µL when density (g/mL) or molarity (M) is specified. */
  readonly vol_ul: number | null;
}

export interface StoichTableDto {
  readonly scale_mmol: number;
  readonly isolated_mg: number | null;
  readonly theoretical_yield_mg: number | null;
  readonly yield_pct: number | null;
  readonly has_reaction_arrow: boolean;
  readonly rows: readonly StoichRowResultDto[];
  /** Optional pre-rendered export strings from the Rust backend. */
  readonly markdown?: string | null;
  readonly csv?: string | null;
  readonly tsv?: string | null;
}

export interface StoichiometryPanelProps {
  /** Controls visibility of the stoichiometry panel. */
  readonly open: boolean;
  /** Called when the user closes the modal/drawer (Escape, backdrop, or close button). */
  readonly onClose: () => void;
  /** Latest backend stoichiometry table (or null when empty/uninitialized). */
  readonly table: StoichTableDto | null;
  /** Triggered whenever rows, scale (mmol), or isolated product mass (mg) change. */
  readonly onRecompute: (
    rows: readonly StoichRowInputDto[],
    scaleMmol: number,
    isolatedMg: number | null,
  ) => void;
  /** Optional hook notified after copying Markdown, CSV, or TSV. */
  readonly onCopyExport?: (format: StoichCopyFormat, content: string) => void;
  /** Optional header title (default: "Reaction Stoichiometry"). */
  readonly title?: string;
  /** Optional subtitle shown beside the title (e.g. study or scheme name). */
  readonly subtitle?: string | null;
  /** True while Rust verification is in flight. */
  readonly syncing?: boolean;
  /** Presentation mode: centered archival modal (default) or docked right/bottom drawer. */
  readonly variant?: "modal" | "drawer";
}

// ============================================================================
// Pure Stoichiometry Engine & ELN Export Formatters
// ============================================================================

const SUBSCRIPT_DIGITS: Record<string, string> = {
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
};

const ROLE_OPTIONS: readonly { readonly value: StoichRole; readonly label: string }[] = [
  { value: "reactant", label: "Reactant" },
  { value: "reagent", label: "Reagent" },
  { value: "catalyst", label: "Catalyst" },
  { value: "solvent", label: "Solvent" },
  { value: "product", label: "Product" },
];

/** Formats an ASCII molecular formula like "C12H10O2" with Unicode subscripts ("C₁₂H₁₀O₂"). */
export function formatFormulaSubscripts(formula: string): string {
  if (!formula) return "";
  return formula.replace(/([A-Za-z)\]])(\d+)/g, (_match, prefix: string, digits: string) => {
    const sub = digits
      .split("")
      .map((ch) => SUBSCRIPT_DIGITS[ch] ?? ch)
      .join("");
    return `${prefix}${sub}`;
  });
}

function resolveUnit(row: StoichRowInputDto): ConcentrationUnit {
  if (row.concentration_unit) return row.concentration_unit;
  if (row.molarity_m != null && Number.isFinite(row.molarity_m) && row.molarity_m > 0) {
    return "molar";
  }
  return "g_ml";
}

/**
 * Instant client-side stoichiometry calculator providing zero-latency preview
 * while the Rust backend verifies and syncs exact CIAAW values.
 */
export function computeLocalStoichTable(
  rows: readonly StoichRowInputDto[],
  scaleMmol: number,
  isolatedMg: number | null,
  hasReactionArrow = true,
): StoichTableDto {
  const safeScale = Number.isFinite(scaleMmol) && scaleMmol >= 0 ? scaleMmol : 0;
  const limitingRow = rows.find((r) => r.is_limiting && r.role !== "product");
  const refEquiv =
    limitingRow && Number.isFinite(limitingRow.equivalents) && limitingRow.equivalents > 0
      ? limitingRow.equivalents
      : 1;

  const computedRows: StoichRowResultDto[] = rows.map((row) => {
    const equiv = Number.isFinite(row.equivalents) && row.equivalents >= 0 ? row.equivalents : 0;
    const mw = Number.isFinite(row.mw) && row.mw >= 0 ? row.mw : 0;
    const purity =
      Number.isFinite(row.purity_pct) && row.purity_pct > 0
        ? Math.min(100, row.purity_pct)
        : 100;

    const mmol = safeScale * (equiv / refEquiv);
    const pureMassMg = mmol * mw;
    const massMg = row.role === "product" ? pureMassMg : pureMassMg / (purity / 100);

    const unit = resolveUnit(row);
    let volUl: number | null = null;
    if (unit === "molar") {
      if (row.molarity_m != null && Number.isFinite(row.molarity_m) && row.molarity_m > 0) {
        // 1 mmol / 1 M = 1 mL = 1000 µL
        volUl = (mmol * 1000) / row.molarity_m;
      }
    } else if (row.density_g_ml != null && Number.isFinite(row.density_g_ml) && row.density_g_ml > 0) {
      // 1 mg / (1 g/mL) = 1 µL
      volUl = massMg / row.density_g_ml;
    }

    return {
      ...row,
      concentration_unit: unit,
      mmol,
      mass_mg: massMg,
      vol_ul: volUl,
    };
  });

  const primaryProduct = computedRows.find((r) => r.role === "product" && r.mw > 0 && r.mass_mg > 0);
  const theoreticalYieldMg = primaryProduct ? primaryProduct.mass_mg : null;
  const validIsolated =
    isolatedMg !== null && Number.isFinite(isolatedMg) && isolatedMg >= 0 ? isolatedMg : null;
  const yieldPct =
    validIsolated !== null && theoreticalYieldMg !== null && theoreticalYieldMg > 0
      ? (validIsolated / theoreticalYieldMg) * 100
      : null;

  return {
    scale_mmol: safeScale,
    isolated_mg: validIsolated,
    theoretical_yield_mg: theoreticalYieldMg,
    yield_pct: yieldPct,
    has_reaction_arrow: hasReactionArrow,
    rows: computedRows,
  };
}

function formatRoleTitle(role: StoichRole): string {
  switch (role) {
    case "reactant":
      return "Reactant";
    case "reagent":
      return "Reagent";
    case "catalyst":
      return "Catalyst";
    case "solvent":
      return "Solvent";
    case "product":
      return "Product";
  }
}

function formatDensityOrMolarity(row: StoichRowResultDto): string {
  const unit = resolveUnit(row);
  if (unit === "molar" && row.molarity_m != null && Number.isFinite(row.molarity_m) && row.molarity_m > 0) {
    return `${row.molarity_m.toFixed(2)} M`;
  }
  if (row.density_g_ml != null && Number.isFinite(row.density_g_ml) && row.density_g_ml > 0) {
    return `${row.density_g_ml.toFixed(3)} g/mL`;
  }
  return "";
}

function fmtMass(mg: number): string {
  if (!Number.isFinite(mg) || mg <= 0) return "—";
  return mg >= 1000 ? mg.toFixed(1) : mg >= 10 ? mg.toFixed(1) : mg.toFixed(2);
}

function fmtVol(ul: number | null): string {
  if (ul === null || !Number.isFinite(ul) || ul <= 0) return "—";
  return ul >= 100 ? ul.toFixed(1) : ul.toFixed(2);
}

function escapeCsvCell(value: string): string {
  if (/[",\n\r]/.test(value)) {
    return `"${value.replace(/"/g, '""')}"`;
  }
  return value;
}

function escapeMdCell(value: string): string {
  return value.replace(/\|/g, "\\|").replace(/\r?\n/g, " ");
}

export function formatStoichMarkdown(table: StoichTableDto): string {
  const lines: string[] = [];
  const meta: string[] = [`**Scale:** ${table.scale_mmol.toFixed(2)} mmol`];
  if (table.theoretical_yield_mg !== null) {
    meta.push(`**Theoretical Yield:** ${fmtMass(table.theoretical_yield_mg)} mg`);
  }
  if (table.isolated_mg !== null) {
    meta.push(`**Isolated:** ${fmtMass(table.isolated_mg)} mg`);
  }
  if (table.yield_pct !== null) {
    meta.push(`**% Yield:** ${table.yield_pct.toFixed(1)}%`);
  }
  lines.push(meta.join(" · "));
  lines.push("");
  lines.push("| Role | Name | Formula | MW (g/mol) | Equiv. | mmol | Mass (mg) | Density / M | Vol (µL) | Limiting | Purity (%) |");
  lines.push("| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |");

  for (const r of table.rows) {
    const conc = formatDensityOrMolarity(r) || "—";
    lines.push(
      `| ${escapeMdCell(formatRoleTitle(r.role))} | ${escapeMdCell(r.name || "—")} | ${escapeMdCell(r.formula || "—")} | ${r.mw > 0 ? r.mw.toFixed(2) : "—"} | ${r.equivalents.toFixed(2)} | ${r.mmol.toFixed(3)} | ${fmtMass(r.mass_mg)} | ${conc} | ${fmtVol(r.vol_ul)} | ${r.is_limiting ? "✓" : ""} | ${r.purity_pct.toFixed(0)} |`,
    );
  }
  return lines.join("\n");
}

export function formatStoichCsv(table: StoichTableDto): string {
  const headers = [
    "Role",
    "Name",
    "Formula",
    "MW (g/mol)",
    "Equiv",
    "mmol",
    "Mass (mg)",
    "Density / M",
    "Vol (uL)",
    "Limiting",
    "Purity (%)",
  ];
  const lines = [headers.map(escapeCsvCell).join(",")];
  for (const r of table.rows) {
    lines.push(
      [
        formatRoleTitle(r.role),
        r.name,
        r.formula,
        r.mw > 0 ? r.mw.toFixed(2) : "",
        r.equivalents.toFixed(2),
        r.mmol.toFixed(3),
        r.mass_mg > 0 ? r.mass_mg.toFixed(2) : "",
        formatDensityOrMolarity(r),
        r.vol_ul !== null && r.vol_ul > 0 ? r.vol_ul.toFixed(2) : "",
        r.is_limiting ? "Yes" : "No",
        r.purity_pct.toFixed(1),
      ]
        .map(escapeCsvCell)
        .join(","),
    );
  }
  if (table.yield_pct !== null && table.isolated_mg !== null) {
    lines.push(
      [
        "Summary",
        "Isolated Yield",
        "",
        "",
        "",
        table.scale_mmol.toFixed(3),
        table.isolated_mg.toFixed(2),
        "",
        "",
        "",
        `${table.yield_pct.toFixed(1)}%`,
      ]
        .map(escapeCsvCell)
        .join(","),
    );
  }
  return lines.join("\n");
}

export function formatStoichTsv(table: StoichTableDto): string {
  const headers = [
    "Role",
    "Name",
    "Formula",
    "MW (g/mol)",
    "Equiv.",
    "mmol",
    "Mass (mg)",
    "Density / M",
    "Vol (µL)",
    "Limiting",
    "Purity (%)",
  ];
  const clean = (s: string): string => s.replace(/[\t\r\n]+/g, " ");
  const lines = [headers.join("\t")];
  for (const r of table.rows) {
    lines.push(
      [
        formatRoleTitle(r.role),
        clean(r.name),
        clean(r.formula),
        r.mw > 0 ? r.mw.toFixed(2) : "",
        r.equivalents.toFixed(2),
        r.mmol.toFixed(3),
        r.mass_mg > 0 ? r.mass_mg.toFixed(2) : "",
        formatDensityOrMolarity(r),
        r.vol_ul !== null && r.vol_ul > 0 ? r.vol_ul.toFixed(2) : "",
        r.is_limiting ? "Yes" : "",
        r.purity_pct.toFixed(1),
      ].join("\t"),
    );
  }
  if (table.yield_pct !== null && table.isolated_mg !== null) {
    lines.push(
      [
        "Yield",
        `Scale ${table.scale_mmol.toFixed(2)} mmol`,
        "",
        "",
        "",
        "",
        `${table.isolated_mg.toFixed(2)} mg isolated`,
        "",
        "",
        "",
        `${table.yield_pct.toFixed(1)}%`,
      ].join("\t"),
    );
  }
  return lines.join("\n");
}

async function copyTextSafe(text: string): Promise<boolean> {
  try {
    if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
      await navigator.clipboard.writeText(text);
      return true;
    }
  } catch {
    // Fall through to legacy textarea copy.
  }
  try {
    if (typeof document === "undefined") return false;
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.setAttribute("readonly", "");
    ta.style.position = "fixed";
    ta.style.opacity = "0";
    ta.style.pointerEvents = "none";
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand("copy");
    document.body.removeChild(ta);
    return ok;
  } catch {
    return false;
  }
}

function toInputRow(r: StoichRowResultDto): StoichRowInputDto {
  return {
    id: r.id,
    role: r.role,
    name: r.name,
    formula: r.formula,
    mw: r.mw,
    equivalents: r.equivalents,
    density_g_ml: r.density_g_ml ?? null,
    molarity_m: r.molarity_m ?? null,
    concentration_unit: resolveUnit(r),
    is_limiting: r.is_limiting,
    purity_pct: r.purity_pct,
    smiles: r.smiles ?? null,
    source_component_id: r.source_component_id ?? null,
  };
}

function parseOptionalNumber(raw: string): number | null {
  const trimmed = raw.trim();
  if (!trimmed) return null;
  const n = Number(trimmed);
  return Number.isFinite(n) && n >= 0 ? n : null;
}

interface NumericCellInputProps {
  readonly value: number | null;
  readonly onCommit: (next: number | null) => void;
  readonly allowEmpty?: boolean;
  readonly step?: string;
  readonly min?: string;
  readonly max?: string;
  readonly placeholder?: string;
  readonly width?: number;
  readonly disabled?: boolean;
  readonly ariaLabel: string;
}

/**
 * Controlled numeric table input that preserves partial keystrokes (e.g. clearing or typing "0.")
 * while still emitting instant live updates whenever the value parses cleanly.
 */
const NumericCellInput: React.FC<NumericCellInputProps> = ({
  value,
  onCommit,
  allowEmpty = false,
  step = "any",
  min = "0",
  max,
  placeholder,
  width,
  disabled = false,
  ariaLabel,
}) => {
  const [focused, setFocused] = useState<boolean>(false);
  const [draft, setDraft] = useState<string>(() => (value !== null && Number.isFinite(value) ? String(value) : ""));

  useEffect(() => {
    if (!focused) {
      setDraft(value !== null && Number.isFinite(value) ? String(value) : "");
    }
  }, [value, focused]);

  return (
    <input
      type="number"
      step={step}
      min={min}
      max={max}
      disabled={disabled}
      placeholder={placeholder}
      aria-label={ariaLabel}
      className="bs-st-cell-input is-mono is-num"
      style={{ width, opacity: disabled ? 0.45 : 1 }}
      value={draft}
      onFocus={() => setFocused(true)}
      onBlur={() => {
        setFocused(false);
        const parsed = parseOptionalNumber(draft);
        if (parsed === null) {
          if (allowEmpty) {
            onCommit(null);
            setDraft("");
          } else {
            setDraft(value !== null && Number.isFinite(value) ? String(value) : "");
          }
        } else {
          setDraft(String(parsed));
        }
      }}
      onChange={(e) => {
        const raw = e.target.value;
        setDraft(raw);
        if (raw.trim() === "") {
          if (allowEmpty) onCommit(null);
          return;
        }
        const parsed = parseOptionalNumber(raw);
        if (parsed !== null) {
          onCommit(parsed);
        }
      }}
    />
  );
};

// ============================================================================
// Scoped Archival / Obsidian-Crimson Styles (Injected Once, Zero app.css Edits)
// ============================================================================

const STYLE_ID = "bondsmith-stoichiometry-panel-styles";

const COMPONENT_STYLES = `
.bs-st-backdrop {
  position: fixed;
  inset: 0;
  background: var(--backdrop);
  display: flex;
  align-items: center;
  justify-content: center;
  padding: 20px;
  z-index: 52;
}

.bs-st-backdrop.is-drawer {
  align-items: flex-end;
  padding: 0;
}

.bs-st-dialog {
  width: min(1060px, 95vw);
  max-height: 86vh;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  display: flex;
  flex-direction: column;
  overflow: hidden;
  color: var(--ink-primary);
}

.bs-st-dialog.is-drawer {
  width: 100%;
  max-height: 54vh;
  border-radius: 12px 12px 0 0;
  border-left: none;
  border-right: none;
  border-bottom: none;
}

.bs-st-header {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 12px 16px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
}

.bs-st-header-left {
  display: flex;
  align-items: center;
  gap: 8px;
  min-width: 0;
}

.bs-st-accent-dot {
  width: 7px;
  height: 7px;
  border-radius: 50%;
  background: var(--accent);
  flex-shrink: 0;
}

.bs-st-title {
  font-size: 13px;
  font-weight: 600;
  color: var(--ink-primary);
  white-space: nowrap;
}

.bs-st-subtitle {
  font-size: 11.5px;
  color: var(--ink-muted);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-st-sync-pill {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 2px 6px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-muted);
  white-space: nowrap;
}

.bs-st-scalebar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 10px 14px;
  padding: 10px 16px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
}

.bs-st-controls {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 12px;
}

.bs-st-field {
  display: inline-flex;
  align-items: center;
  gap: 6px;
}

.bs-st-field-label {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-st-input-wrap {
  display: inline-flex;
  align-items: center;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  overflow: hidden;
}

.bs-st-input-wrap:focus-within {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-st-num-input {
  width: 72px;
  padding: 4px 7px;
  border: none;
  background: transparent;
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
  font-size: 11.5px;
  font-weight: 500;
  color: var(--ink-primary);
  text-align: right;
  outline: none;
  user-select: text;
}

.bs-st-unit-suffix {
  padding: 0 7px 0 2px;
  font-family: var(--font-mono);
  font-size: 10px;
  color: var(--ink-muted);
  user-select: none;
}

.bs-st-yield-badge {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 4px 9px;
  border-radius: 999px;
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
  font-size: 11.5px;
  font-weight: 600;
  color: var(--ok);
  background: color-mix(in srgb, var(--ok) 13%, transparent);
  border: 1px solid color-mix(in srgb, var(--ok) 34%, transparent);
  white-space: nowrap;
}

.bs-st-yield-badge.is-over {
  color: var(--lint-warning);
  background: var(--lint-warning-bg);
  border-color: color-mix(in srgb, var(--lint-warning) 36%, transparent);
}

.bs-st-theo-hint {
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
  font-size: 10.5px;
  color: var(--ink-muted);
  white-space: nowrap;
}

.bs-st-copy-group {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  flex-wrap: wrap;
}

.bs-st-copy-btn {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  padding: 5px 8px;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11px;
  font-weight: 500;
  line-height: 1.2;
  cursor: pointer;
  white-space: nowrap;
  transition: background 100ms ease, border-color 100ms ease, color 100ms ease;
}

.bs-st-copy-btn:hover:not(:disabled) {
  background: var(--bg-hover);
}

.bs-st-copy-btn:disabled {
  opacity: 0.45;
  cursor: not-allowed;
}

.bs-st-copy-btn.is-copied {
  border-color: color-mix(in srgb, var(--ok) 45%, transparent);
  background: color-mix(in srgb, var(--ok) 11%, transparent);
  color: var(--ok);
}

.bs-st-banner {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 7px 16px;
  background: var(--info-bg);
  border-bottom: 1px solid color-mix(in srgb, var(--info-ink) 20%, transparent);
  color: var(--info-ink);
  font-size: 11.5px;
  line-height: 1.4;
}

.bs-st-body {
  flex: 1;
  min-height: 0;
  overflow: auto;
  background: var(--bg-elevated);
}

.bs-st-empty {
  display: flex;
  flex-direction: column;
  align-items: center;
  justify-content: center;
  text-align: center;
  gap: 10px;
  padding: 42px 24px;
  max-width: 440px;
  margin: 0 auto;
}

.bs-st-empty-icon {
  width: 38px;
  height: 38px;
  border-radius: 10px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  display: flex;
  align-items: center;
  justify-content: center;
  color: var(--accent);
}

.bs-st-empty-title {
  margin: 0;
  font-size: 13px;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-st-empty-desc {
  margin: 0;
  font-size: 12px;
  line-height: 1.5;
  color: var(--ink-secondary);
}

.bs-st-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
  font-variant-numeric: tabular-nums;
}

.bs-st-table thead th {
  position: sticky;
  top: 0;
  z-index: 2;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-strong);
  padding: 7px 8px;
  text-align: left;
  font-size: 10px;
  font-weight: 600;
  letter-spacing: 0.04em;
  text-transform: uppercase;
  color: var(--ink-muted);
  white-space: nowrap;
}

.bs-st-table thead th.is-num,
.bs-st-table tbody td.is-num {
  text-align: right;
}

.bs-st-table thead th.is-center,
.bs-st-table tbody td.is-center {
  text-align: center;
}

.bs-st-table tbody tr {
  border-bottom: 1px solid var(--border-subtle);
  transition: background 90ms ease;
}

.bs-st-table tbody tr:hover {
  background: var(--bg-hover);
}

.bs-st-table tbody tr.is-limiting {
  background: color-mix(in srgb, var(--accent) 4%, transparent);
}

.bs-st-table tbody tr.is-limiting:hover {
  background: color-mix(in srgb, var(--accent) 8%, transparent);
}

.bs-st-table tbody td {
  padding: 6px 8px;
  vertical-align: middle;
  white-space: nowrap;
}

.bs-st-role-select {
  appearance: none;
  border-radius: 5px;
  padding: 3px 7px;
  font-size: 10.5px;
  font-weight: 600;
  line-height: 1.2;
  cursor: pointer;
  border: 1px solid transparent;
  outline: none;
}

.bs-st-role-select.is-reactant {
  background: var(--accent-tint);
  color: var(--accent-ink);
  border-color: color-mix(in srgb, var(--accent) 28%, transparent);
}

.bs-st-role-select.is-reagent,
.bs-st-role-select.is-catalyst {
  background: var(--info-bg);
  color: var(--info-ink);
  border-color: color-mix(in srgb, var(--info-ink) 26%, transparent);
}

.bs-st-role-select.is-solvent {
  background: var(--bg-segmented);
  color: var(--ink-secondary);
  border-color: var(--border-strong);
}

.bs-st-role-select.is-product {
  background: color-mix(in srgb, var(--ok) 12%, transparent);
  color: var(--ok);
  border-color: color-mix(in srgb, var(--ok) 30%, transparent);
}

.bs-st-cell-input {
  width: 100%;
  min-width: 0;
  padding: 4px 6px;
  border-radius: 5px;
  border: 1px solid transparent;
  background: transparent;
  color: var(--ink-primary);
  font-size: 11.5px;
  outline: none;
  user-select: text;
  transition: border-color 100ms ease, background 100ms ease;
}

.bs-st-cell-input:hover {
  border-color: var(--border-subtle);
  background: var(--bg-panel);
}

.bs-st-cell-input:focus {
  border-color: var(--accent);
  background: var(--bg-elevated);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-st-cell-input.is-mono {
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
}

.bs-st-cell-input.is-num {
  text-align: right;
}

.bs-st-formula-display {
  display: inline-flex;
  align-items: center;
  min-width: 72px;
  padding: 4px 6px;
  border-radius: 5px;
  border: 1px solid transparent;
  font-family: var(--font-chem);
  font-size: 11.5px;
  color: var(--ink-primary);
  cursor: text;
}

.bs-st-formula-display:hover {
  border-color: var(--border-subtle);
  background: var(--bg-panel);
}

.bs-st-computed {
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
  font-size: 11.5px;
  color: var(--ink-primary);
}

.bs-st-computed.is-strong {
  font-weight: 600;
}

.bs-st-computed.is-muted {
  color: var(--ink-muted);
}

.bs-st-conc-cell {
  display: inline-flex;
  align-items: center;
  gap: 3px;
}

.bs-st-unit-toggle {
  padding: 2px 5px;
  border-radius: 4px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  cursor: pointer;
  white-space: nowrap;
}

.bs-st-unit-toggle:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-st-radio-btn {
  width: 18px;
  height: 18px;
  border-radius: 50%;
  border: 1.5px solid var(--border-strong);
  background: var(--bg-elevated);
  display: inline-flex;
  align-items: center;
  justify-content: center;
  cursor: pointer;
  padding: 0;
  transition: border-color 110ms ease, background 110ms ease;
}

.bs-st-radio-btn:hover:not(:disabled) {
  border-color: var(--accent);
}

.bs-st-radio-btn.is-checked {
  border-color: var(--accent);
  background: var(--accent-tint);
}

.bs-st-radio-btn:disabled {
  opacity: 0.3;
  cursor: not-allowed;
}

.bs-st-radio-dot {
  width: 8px;
  height: 8px;
  border-radius: 50%;
  background: var(--accent);
}

.bs-st-remove-btn {
  width: 22px;
  height: 22px;
  border: none;
  border-radius: 5px;
  background: transparent;
  color: var(--ink-muted);
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  font-size: 14px;
  line-height: 1;
}

.bs-st-remove-btn:hover {
  background: var(--lint-error-bg);
  color: var(--danger);
}

.bs-st-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 10px 16px;
  background: var(--bg-panel);
  border-top: 1px solid var(--border-subtle);
  flex-shrink: 0;
}

.bs-st-footer-left {
  display: flex;
  align-items: center;
  gap: 8px;
  min-width: 0;
}

.bs-st-toast {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  padding: 3px 8px;
  border-radius: 999px;
  font-size: 11px;
  font-weight: 500;
  color: var(--ok);
  background: color-mix(in srgb, var(--ok) 12%, transparent);
  border: 1px solid color-mix(in srgb, var(--ok) 30%, transparent);
  white-space: nowrap;
}
`;

function ensureStyles(): void {
  if (typeof document === "undefined") return;
  if (document.getElementById(STYLE_ID)) return;
  const style = document.createElement("style");
  style.id = STYLE_ID;
  style.textContent = COMPONENT_STYLES;
  document.head.appendChild(style);
}

// ============================================================================
// Component
// ============================================================================

export const StoichiometryPanel: React.FC<StoichiometryPanelProps> = React.memo(
  ({
    open,
    onClose,
    table,
    onRecompute,
    onCopyExport,
    title = "Reaction Stoichiometry",
    subtitle,
    syncing = false,
    variant = "modal",
  }) => {
    useLayoutEffect(() => {
      ensureStyles();
    }, []);

    const [rows, setRows] = useState<readonly StoichRowInputDto[]>(() =>
      table ? table.rows.map(toInputRow) : [],
    );
    const [scaleMmol, setScaleMmol] = useState<number>(() =>
      table && Number.isFinite(table.scale_mmol) ? table.scale_mmol : 0.5,
    );
    const [scaleDraft, setScaleDraft] = useState<string>(() =>
      (table && Number.isFinite(table.scale_mmol) ? table.scale_mmol : 0.5).toFixed(2),
    );
    const [isolatedMg, setIsolatedMg] = useState<number | null>(() => table?.isolated_mg ?? null);
    const [isolatedDraft, setIsolatedDraft] = useState<string>(() =>
      table?.isolated_mg != null && Number.isFinite(table.isolated_mg)
        ? String(table.isolated_mg)
        : "",
    );
    const [editingFormulaId, setEditingFormulaId] = useState<string | null>(null);
    const [copiedFormat, setCopiedFormat] = useState<StoichCopyFormat | null>(null);
    const [localDirty, setLocalDirty] = useState<boolean>(false);

    const copyTimerRef = useRef<number | null>(null);
    const rowSeqRef = useRef<number>(1);
    const prevTableRef = useRef<StoichTableDto | null>(table);
    const scaleInputRef = useRef<HTMLInputElement | null>(null);
    const isolatedInputRef = useRef<HTMLInputElement | null>(null);
    const scaleFocusedRef = useRef<boolean>(false);
    const isolatedFocusedRef = useRef<boolean>(false);

    // Sync incoming Rust-verified table updates when `table` prop identity changes,
    // without clobbering active scale/isolated drafts while their inputs are focused.
    useEffect(() => {
      if (table === prevTableRef.current) return;
      prevTableRef.current = table;
      const scaleFocused =
        scaleFocusedRef.current ||
        (typeof document !== "undefined" && document.activeElement === scaleInputRef.current);
      const isolatedFocused =
        isolatedFocusedRef.current ||
        (typeof document !== "undefined" && document.activeElement === isolatedInputRef.current);

      if (!table) {
        setRows([]);
        setScaleMmol(0.5);
        if (!scaleFocused) setScaleDraft("0.50");
        setIsolatedMg(null);
        if (!isolatedFocused) setIsolatedDraft("");
        setLocalDirty(false);
        return;
      }
      setRows(table.rows.map(toInputRow));
      setScaleMmol(table.scale_mmol);
      if (!scaleFocused) setScaleDraft(table.scale_mmol.toFixed(2));
      setIsolatedMg(table.isolated_mg);
      if (!isolatedFocused) {
        setIsolatedDraft(table.isolated_mg != null ? String(table.isolated_mg) : "");
      }
      setLocalDirty(false);
    }, [table]);

    // Escape closes modal/drawer cleanly.
    useEffect(() => {
      if (!open) return;
      const onKey = (e: KeyboardEvent): void => {
        if (e.key === "Escape") {
          e.preventDefault();
          e.stopPropagation();
          onClose();
        }
      };
      window.addEventListener("keydown", onKey, true);
      return () => window.removeEventListener("keydown", onKey, true);
    }, [open, onClose]);

    useEffect(() => {
      return () => {
        if (copyTimerRef.current !== null) {
          window.clearTimeout(copyTimerRef.current);
        }
      };
    }, []);

    const hasReactionArrow = table?.has_reaction_arrow ?? rows.some((r) => r.role === "product");

    const previewTable = useMemo(
      () => computeLocalStoichTable(rows, scaleMmol, isolatedMg, hasReactionArrow),
      [rows, scaleMmol, isolatedMg, hasReactionArrow],
    );

    const commit = useCallback(
      (
        nextRows: readonly StoichRowInputDto[],
        nextScale: number,
        nextIsolated: number | null,
      ): void => {
        setRows(nextRows);
        setScaleMmol(nextScale);
        setIsolatedMg(nextIsolated);
        setLocalDirty(true);
        onRecompute(nextRows, nextScale, nextIsolated);
      },
      [onRecompute],
    );

    const handleScaleChange = useCallback(
      (raw: string): void => {
        setScaleDraft(raw);
        const parsed = parseOptionalNumber(raw);
        if (parsed !== null) {
          commit(rows, parsed, isolatedMg);
        }
      },
      [commit, rows, isolatedMg],
    );

    const handleIsolatedChange = useCallback(
      (raw: string): void => {
        setIsolatedDraft(raw);
        if (raw.trim() === "") {
          commit(rows, scaleMmol, null);
          return;
        }
        const parsed = parseOptionalNumber(raw);
        if (parsed !== null) {
          commit(rows, scaleMmol, parsed);
        }
      },
      [commit, rows, scaleMmol],
    );

    const updateRow = useCallback(
      (id: string, patch: Partial<StoichRowInputDto>): void => {
        const nextRows = rows.map((r) => {
          if (r.id !== id) return r;
          const updated: StoichRowInputDto = { ...r, ...patch };
          // Products cannot remain marked as limiting reagent.
          if (updated.role === "product" && updated.is_limiting) {
            return { ...updated, is_limiting: false };
          }
          return updated;
        });
        commit(nextRows, scaleMmol, isolatedMg);
      },
      [commit, rows, scaleMmol, isolatedMg],
    );

    const handleSelectLimiting = useCallback(
      (id: string): void => {
        const nextRows = rows.map((r) => {
          if (r.id === id) {
            return { ...r, is_limiting: true, equivalents: 1.0 };
          }
          return r.is_limiting ? { ...r, is_limiting: false } : r;
        });
        commit(nextRows, scaleMmol, isolatedMg);
      },
      [commit, rows, scaleMmol, isolatedMg],
    );

    const handleToggleConcUnit = useCallback(
      (row: StoichRowResultDto): void => {
        const currentUnit = resolveUnit(row);
        const nextUnit: ConcentrationUnit = currentUnit === "g_ml" ? "molar" : "g_ml";
        const currentVal = currentUnit === "molar" ? row.molarity_m : row.density_g_ml;
        updateRow(row.id, {
          concentration_unit: nextUnit,
          density_g_ml: nextUnit === "g_ml" ? (currentVal ?? null) : null,
          molarity_m: nextUnit === "molar" ? (currentVal ?? null) : null,
        });
      },
      [updateRow],
    );

    const handleConcValueChange = useCallback(
      (row: StoichRowResultDto, parsed: number | null): void => {
        const unit = resolveUnit(row);
        if (unit === "molar") {
          updateRow(row.id, { concentration_unit: "molar", molarity_m: parsed, density_g_ml: null });
        } else {
          updateRow(row.id, { concentration_unit: "g_ml", density_g_ml: parsed, molarity_m: null });
        }
      },
      [updateRow],
    );

    const handleAddRow = useCallback((): void => {
      const hasLimiting = rows.some((r) => r.is_limiting && r.role !== "product");
      const hasReactant = rows.some((r) => r.role === "reactant");
      const defaultRole: StoichRole = !hasReactant ? "reactant" : "reagent";
      const id = `manual-row-${Date.now()}-${rowSeqRef.current++}`;
      const newRow: StoichRowInputDto = {
        id,
        role: defaultRole,
        name: defaultRole === "reactant" ? "Substrate" : "Reagent",
        formula: "",
        mw: 100.0,
        equivalents: defaultRole === "reactant" && !hasLimiting ? 1.0 : 1.2,
        density_g_ml: null,
        molarity_m: null,
        concentration_unit: "g_ml",
        is_limiting: !hasLimiting,
        purity_pct: 100,
      };
      commit([...rows, newRow], scaleMmol, isolatedMg);
    }, [commit, rows, scaleMmol, isolatedMg]);

    const handleRemoveRow = useCallback(
      (id: string): void => {
        const filtered = rows.filter((r) => r.id !== id);
        // Ensure a non-product limiting reagent stays selected if possible.
        const stillHasLimiting = filtered.some((r) => r.is_limiting && r.role !== "product");
        let nextRows = filtered;
        if (!stillHasLimiting) {
          const firstCandidateIdx = filtered.findIndex((r) => r.role !== "product");
          if (firstCandidateIdx >= 0) {
            nextRows = filtered.map((r, idx) =>
              idx === firstCandidateIdx ? { ...r, is_limiting: true } : r,
            );
          }
        }
        commit(nextRows, scaleMmol, isolatedMg);
      },
      [commit, rows, scaleMmol, isolatedMg],
    );

    const handleCopy = useCallback(
      async (format: StoichCopyFormat): Promise<void> => {
        if (previewTable.rows.length === 0) return;
        const text =
          format === "markdown"
            ? (!localDirty && table?.markdown ? table.markdown : formatStoichMarkdown(previewTable))
            : format === "csv"
              ? (!localDirty && table?.csv ? table.csv : formatStoichCsv(previewTable))
              : !localDirty && table?.tsv
                ? table.tsv
                : formatStoichTsv(previewTable);

        const ok = await copyTextSafe(text);
        if (ok) {
          setCopiedFormat(format);
          onCopyExport?.(format, text);
          if (copyTimerRef.current !== null) {
            window.clearTimeout(copyTimerRef.current);
          }
          copyTimerRef.current = window.setTimeout(() => {
            setCopiedFormat(null);
            copyTimerRef.current = null;
          }, 1800);
        }
      },
      [previewTable, localDirty, table, onCopyExport],
    );

    if (!open) return null;

    const isEmpty = previewTable.rows.length === 0;
    const isSingleMoleculeOnly = !hasReactionArrow && previewTable.rows.length === 1;
    const yieldOver100 = previewTable.yield_pct !== null && previewTable.yield_pct > 100.05;

    return (
      <div
        className={`bs-st-backdrop ${variant === "drawer" ? "is-drawer" : ""}`}
        onClick={onClose}
      >
        <div
          className={`bs-st-dialog ${variant === "drawer" ? "is-drawer" : ""}`}
          role="dialog"
          aria-modal="true"
          aria-label={title}
          onClick={(e) => e.stopPropagation()}
        >
          {/* --------------------------------------------------------------
              Header
             -------------------------------------------------------------- */}
          <header className="bs-st-header">
            <div className="bs-st-header-left">
              <span className="bs-st-accent-dot" aria-hidden="true" />
              <span className="bs-st-title">{title}</span>
              {subtitle && <span className="bs-st-subtitle">· {subtitle}</span>}
              <span className="bs-st-sync-pill" title="Instant local calculation synced with Rust CIAAW engine">
                {syncing ? "Syncing…" : localDirty ? "Live preview" : "CIAAW 2021"}
              </span>
            </div>
            <button
              type="button"
              className="chrome-icon-btn"
              onClick={onClose}
              aria-label="Close stoichiometry table"
              title="Close (Esc)"
            >
              ×
            </button>
          </header>

          {/* --------------------------------------------------------------
              Top Scale Bar + Yield Badge + Copy Export Actions
             -------------------------------------------------------------- */}
          <div className="bs-st-scalebar">
            <div className="bs-st-controls">
              <label className="bs-st-field">
                <span className="bs-st-field-label">Scale</span>
                <span className="bs-st-input-wrap">
                  <input
                    ref={scaleInputRef}
                    type="number"
                    step="0.05"
                    min="0"
                    className="bs-st-num-input"
                    value={scaleDraft}
                    onFocus={() => {
                      scaleFocusedRef.current = true;
                    }}
                    onChange={(e) => handleScaleChange(e.target.value)}
                    onBlur={() => {
                      scaleFocusedRef.current = false;
                      setScaleDraft(scaleMmol.toFixed(2));
                    }}
                    aria-label="Reaction scale in mmol"
                  />
                  <span className="bs-st-unit-suffix">mmol</span>
                </span>
              </label>

              <label className="bs-st-field">
                <span className="bs-st-field-label">Isolated Product</span>
                <span className="bs-st-input-wrap">
                  <input
                    ref={isolatedInputRef}
                    type="number"
                    step="0.1"
                    min="0"
                    placeholder="optional"
                    className="bs-st-num-input"
                    style={{ width: 82 }}
                    value={isolatedDraft}
                    onFocus={() => {
                      isolatedFocusedRef.current = true;
                    }}
                    onChange={(e) => handleIsolatedChange(e.target.value)}
                    onBlur={() => {
                      isolatedFocusedRef.current = false;
                      setIsolatedDraft(isolatedMg != null ? String(isolatedMg) : "");
                    }}
                    aria-label="Isolated product mass in mg"
                  />
                  <span className="bs-st-unit-suffix">mg</span>
                </span>
              </label>

              {previewTable.yield_pct !== null ? (
                <span
                  className={`bs-st-yield-badge ${yieldOver100 ? "is-over" : ""}`}
                  title={
                    previewTable.theoretical_yield_mg !== null
                      ? `Theoretical yield: ${fmtMass(previewTable.theoretical_yield_mg)} mg`
                      : undefined
                  }
                >
                  <span>{previewTable.yield_pct.toFixed(1)}% Yield</span>
                  {yieldOver100 && <span style={{ fontSize: 10 }}>(&gt;100%)</span>}
                </span>
              ) : previewTable.theoretical_yield_mg !== null ? (
                <span className="bs-st-theo-hint">
                  Theo. {fmtMass(previewTable.theoretical_yield_mg)} mg
                </span>
              ) : null}
            </div>

            <div className="bs-st-copy-group">
              <button
                type="button"
                className={`bs-st-copy-btn ${copiedFormat === "markdown" ? "is-copied" : ""}`}
                disabled={isEmpty}
                onClick={() => void handleCopy("markdown")}
                title="Copy GitHub-flavored Markdown lab notebook table"
              >
                {copiedFormat === "markdown" ? "✓ Copied MD" : "Copy Markdown"}
              </button>
              <button
                type="button"
                className={`bs-st-copy-btn ${copiedFormat === "csv" ? "is-copied" : ""}`}
                disabled={isEmpty}
                onClick={() => void handleCopy("csv")}
                title="Copy RFC-4180 CSV"
              >
                {copiedFormat === "csv" ? "✓ Copied CSV" : "Copy CSV"}
              </button>
              <button
                type="button"
                className={`bs-st-copy-btn ${copiedFormat === "tsv" ? "is-copied" : ""}`}
                disabled={isEmpty}
                onClick={() => void handleCopy("tsv")}
                title="Copy tab-separated values for Excel, Numbers, or Word"
              >
                {copiedFormat === "tsv" ? "✓ Copied TSV" : "Copy TSV (Excel/Word)"}
              </button>
            </div>
          </div>

          {/* Single-molecule banner when no reaction arrow is present yet */}
          {isSingleMoleculeOnly && (
            <div className="bs-st-banner">
              <span>
                Single molecule on canvas. Add a reaction arrow (<kbd>E</kbd>) to auto-build a stoichiometry table, or
                click <strong>+ Add Row</strong> to plan manually.
              </span>
              <button type="button" className="secondary-btn" onClick={handleAddRow}>
                + Add Row
              </button>
            </div>
          )}

          {/* --------------------------------------------------------------
              Editable Stoichiometry Table or Empty State
             -------------------------------------------------------------- */}
          <div className="bs-st-body">
            {isEmpty ? (
              <div className="bs-st-empty">
                <div className="bs-st-empty-icon" aria-hidden="true">
                  <svg
                    width="20"
                    height="20"
                    viewBox="0 0 20 20"
                    fill="none"
                    stroke="currentColor"
                    strokeWidth="1.5"
                    strokeLinecap="round"
                    strokeLinejoin="round"
                  >
                    <line x1="3" y1="10" x2="16.5" y2="10" />
                    <polyline points="12.5,6.2 16.5,10 12.5,13.8" />
                  </svg>
                </div>
                <h3 className="bs-st-empty-title">No reaction scheme detected</h3>
                <p className="bs-st-empty-desc">
                  Add a reaction arrow (<kbd>E</kbd>) to auto-build a stoichiometry table, or click{" "}
                  <strong>+ Add Row</strong> to plan manually.
                </p>
                <button type="button" className="primary-btn" onClick={handleAddRow}>
                  + Add Row
                </button>
              </div>
            ) : (
              <div role="radiogroup" aria-label="Limiting reagent selection">
              <table className="bs-st-table" aria-label="Reaction stoichiometry table">
                <thead>
                  <tr>
                    <th className="is-center" title="Limiting reagent (1.00 equiv reference)">
                      Lim.
                    </th>
                    <th>Role</th>
                    <th style={{ minWidth: 140 }}>Name</th>
                    <th style={{ minWidth: 92 }}>Formula</th>
                    <th className="is-num" style={{ width: 80 }}>
                      MW
                    </th>
                    <th className="is-num" style={{ width: 72 }}>
                      Equiv.
                    </th>
                    <th className="is-num" style={{ width: 72 }}>
                      mmol
                    </th>
                    <th className="is-num" style={{ width: 84 }}>
                      Mass (mg)
                    </th>
                    <th className="is-num" style={{ width: 124 }}>
                      Density / M
                    </th>
                    <th className="is-num" style={{ width: 82 }}>
                      Vol (µL)
                    </th>
                    <th className="is-num" style={{ width: 68 }}>
                      Purity %
                    </th>
                    <th className="is-center" style={{ width: 32 }} aria-label="Actions" />
                  </tr>
                </thead>
                <tbody>
                  {previewTable.rows.map((row) => {
                    const unit = resolveUnit(row);
                    const concVal = unit === "molar" ? row.molarity_m : row.density_g_ml;
                    const isProduct = row.role === "product";
                    const volTitle =
                      row.vol_ul !== null && row.vol_ul >= 1000
                        ? `${(row.vol_ul / 1000).toFixed(3)} mL`
                        : undefined;

                    return (
                      <tr key={row.id} className={row.is_limiting ? "is-limiting" : undefined}>
                        {/* Limiting radio toggle */}
                        <td className="is-center">
                          <button
                            type="button"
                            role="radio"
                            aria-checked={row.is_limiting}
                            aria-label={`Set ${row.name || "component"} as limiting reagent`}
                            disabled={isProduct}
                            className={`bs-st-radio-btn ${row.is_limiting ? "is-checked" : ""}`}
                            title={
                              isProduct
                                ? "Products cannot be the limiting reagent"
                                : row.is_limiting
                                  ? "Limiting reagent"
                                  : "Mark as limiting reagent"
                            }
                            onClick={() => handleSelectLimiting(row.id)}
                          >
                            {row.is_limiting && <span className="bs-st-radio-dot" />}
                          </button>
                        </td>

                        {/* Role badge / selector */}
                        <td>
                          <select
                            className={`bs-st-role-select is-${row.role}`}
                            value={row.role}
                            aria-label={`Role for ${row.name || "component"}`}
                            onChange={(e) =>
                              updateRow(row.id, { role: e.target.value as StoichRole })
                            }
                          >
                            {ROLE_OPTIONS.map((opt) => (
                              <option key={opt.value} value={opt.value}>
                                {opt.label}
                              </option>
                            ))}
                          </select>
                        </td>

                        {/* Name */}
                        <td>
                          <input
                            type="text"
                            className="bs-st-cell-input"
                            value={row.name}
                            placeholder="Component name"
                            aria-label="Component name"
                            onChange={(e) => updateRow(row.id, { name: e.target.value })}
                          />
                        </td>

                        {/* Formula (renders clean Unicode subscripts when not actively editing) */}
                        <td>
                          {editingFormulaId === row.id ? (
                            <input
                              type="text"
                              autoFocus
                              className="bs-st-cell-input is-mono"
                              value={row.formula}
                              placeholder="C6H6"
                              aria-label="Molecular formula"
                              spellCheck={false}
                              onChange={(e) => updateRow(row.id, { formula: e.target.value })}
                              onBlur={() => setEditingFormulaId(null)}
                              onKeyDown={(e) => {
                                if (e.key === "Enter") setEditingFormulaId(null);
                              }}
                            />
                          ) : (
                            <span
                              className="bs-st-formula-display"
                              role="button"
                              tabIndex={0}
                              title="Click to edit molecular formula"
                              onClick={() => setEditingFormulaId(row.id)}
                              onKeyDown={(e) => {
                                if (e.key === "Enter" || e.key === " ") {
                                  e.preventDefault();
                                  setEditingFormulaId(row.id);
                                }
                              }}
                            >
                              {row.formula ? (
                                formatFormulaSubscripts(row.formula)
                              ) : (
                                <span className="muted">—</span>
                              )}
                            </span>
                          )}
                        </td>

                        {/* MW */}
                        <td className="is-num">
                          <NumericCellInput
                            value={row.mw > 0 ? row.mw : null}
                            allowEmpty
                            step="0.01"
                            width={72}
                            placeholder="0.00"
                            ariaLabel={`Molecular weight for ${row.name || "component"}`}
                            onCommit={(v) => updateRow(row.id, { mw: v ?? 0 })}
                          />
                        </td>

                        {/* Equivalents */}
                        <td className="is-num">
                          <NumericCellInput
                            value={row.equivalents}
                            step="0.05"
                            width={64}
                            ariaLabel={`Equivalents for ${row.name || "component"}`}
                            onCommit={(v) => {
                              if (v !== null) updateRow(row.id, { equivalents: v });
                            }}
                          />
                        </td>

                        {/* Calculated mmol */}
                        <td className="is-num">
                          <span className="bs-st-computed">{row.mmol.toFixed(3)}</span>
                        </td>

                        {/* Calculated Mass (mg) */}
                        <td className="is-num">
                          <span
                            className={`bs-st-computed ${row.mass_mg > 0 ? "is-strong" : "is-muted"}`}
                            title={
                              isProduct
                                ? "Theoretical yield (100%)"
                                : row.purity_pct < 100
                                  ? `Adjusted for ${row.purity_pct}% purity`
                                  : undefined
                            }
                          >
                            {fmtMass(row.mass_mg)}
                          </span>
                        </td>

                        {/* Density (g/mL) or Molarity (M) */}
                        <td className="is-num">
                          <span className="bs-st-conc-cell">
                            <NumericCellInput
                              value={concVal ?? null}
                              allowEmpty
                              step={unit === "molar" ? "0.1" : "0.001"}
                              width={62}
                              placeholder="—"
                              ariaLabel={`${unit === "molar" ? "Molarity (M)" : "Density (g/mL)"} for ${row.name || "component"}`}
                              onCommit={(v) => handleConcValueChange(row, v)}
                            />
                            <button
                              type="button"
                              className="bs-st-unit-toggle"
                              onClick={() => handleToggleConcUnit(row)}
                              title="Switch between neat liquid density (g/mL) and solution molarity (M)"
                            >
                              {unit === "molar" ? "M" : "g/mL"}
                            </button>
                          </span>
                        </td>

                        {/* Calculated Volume (µL) */}
                        <td className="is-num">
                          <span
                            className={`bs-st-computed ${row.vol_ul !== null ? "" : "is-muted"}`}
                            title={volTitle}
                          >
                            {fmtVol(row.vol_ul)}
                          </span>
                        </td>

                        {/* Purity % */}
                        <td className="is-num">
                          <NumericCellInput
                            value={row.purity_pct}
                            step="1"
                            min="1"
                            max="100"
                            width={54}
                            disabled={isProduct}
                            ariaLabel={`Purity percentage for ${row.name || "component"}`}
                            onCommit={(v) => {
                              if (v !== null && v > 0) {
                                updateRow(row.id, { purity_pct: Math.min(100, v) });
                              }
                            }}
                          />
                        </td>

                        {/* Remove row */}
                        <td className="is-center">
                          <button
                            type="button"
                            className="bs-st-remove-btn"
                            onClick={() => handleRemoveRow(row.id)}
                            aria-label={`Remove ${row.name || "row"}`}
                            title="Remove row"
                          >
                            ×
                          </button>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
              </div>
            )}
          </div>

          {/* --------------------------------------------------------------
              Footer
             -------------------------------------------------------------- */}
          <footer className="bs-st-footer">
            <div className="bs-st-footer-left">
              <button type="button" className="secondary-btn" onClick={handleAddRow}>
                + Add Row
              </button>
              <span className="muted" style={{ fontSize: 11 }}>
                {previewTable.rows.length} component{previewTable.rows.length === 1 ? "" : "s"}
              </span>
              {copiedFormat && (
                <span className="bs-st-toast" role="status" aria-live="polite">
                  ✓ Copied {copiedFormat.toUpperCase()} to clipboard
                </span>
              )}
            </div>
            <button type="button" className="primary-btn" onClick={onClose}>
              Done
            </button>
          </footer>
        </div>
      </div>
    );
  },
);

import React, { useCallback, useEffect, useId, useLayoutEffect, useMemo, useRef, useState } from "react";

// ============================================================================
// Public DTO & Prop Interfaces
// ============================================================================

export type EsiAdduct = "M+H" | "M+Na" | "M-H" | "M+Cl";

export type PkaKind = "acidic" | "basic";

export interface PkaEstimateDto {
  readonly kind: PkaKind;
  /** Estimated pKa value (e.g., 4.2). */
  readonly value: number;
  /** Ionizable motif label (e.g., "Carboxylic acid", "Tertiary amine"). */
  readonly group: string;
  /** Optional atom ID on canvas for cross-highlighting. */
  readonly atom_id?: string | null;
}

export type StructuralAlertSeverity = "warning" | "error" | "info";

export interface StructuralAlertDto {
  readonly id: string;
  /** Alert rule set (e.g., "PAINS", "Brenk", "Reactive"). */
  readonly family: string;
  readonly name: string;
  readonly description: string;
  readonly severity?: StructuralAlertSeverity;
  readonly atom_ids?: readonly string[];
}

export interface PhyschemDescriptorsDto {
  /** Calculated octanol-water partition coefficient (cLogP). */
  readonly clogp: number;
  /** Topological Polar Surface Area (Å²). */
  readonly tpsa: number;
  /** Hydrogen-bond donors. */
  readonly hbd: number;
  /** Hydrogen-bond acceptors. */
  readonly hba: number;
  /** Rotatable bond count. */
  readonly rot_bonds: number;
  /** Fraction of sp³ hybridized carbons (0.0 – 1.0). */
  readonly fsp3: number;
  /** Quantitative Estimate of Drug-likeness (0.0 – 1.0). */
  readonly qed: number;
  /** Optional molecular weight (g/mol) for Lipinski tooltip context. */
  readonly mw?: number;
  /** Lipinski Rule-of-5 violation count (0–4). */
  readonly lipinski_violations: number;
  /** Lipinski Rule-of-5 pass flag. */
  readonly lipinski_pass: boolean;
  /** Veber oral bioavailability pass flag (TPSA ≤ 140 Å² and RotB ≤ 10). */
  readonly veber_pass: boolean;
  /** Estimated acidic/basic pKa sites. */
  readonly pka_estimates: readonly PkaEstimateDto[];
  /** Structural / PAINS / Brenk alerts, if any. */
  readonly structural_alerts: readonly StructuralAlertDto[];
  /** Offline IUPAC name, when available. */
  readonly iupac_name?: string | null;
}

export interface IsotopePeakDto {
  /** Exact m/z value of the isotopologue peak. */
  readonly mz: number;
  /** Relative intensity normalized to 0–100 (base peak = 100.0). */
  readonly rel_intensity: number;
  /** Optional absolute probability (0–1). */
  readonly probability?: number;
  /** Nominal mass offset from monoisotopic peak (0 = M, 1 = M+1, 2 = M+2, …). */
  readonly nominal_offset?: number;
  /** Optional explicit label (e.g. "M", "M+1", "M+2"). */
  readonly label?: string;
}

export interface IsotopeEnvelopePointDto {
  readonly mz: number;
  /** Relative intensity normalized to 0–100. */
  readonly intensity: number;
}

export interface IsotopePatternDto {
  readonly adduct: EsiAdduct;
  /** Optional formula string for the ionized adduct species. */
  readonly formula?: string;
  /** Charge state (+1 or -1). */
  readonly charge?: number;
  /** Monoisotopic exact m/z (M peak). */
  readonly monoisotopic_mz: number;
  /** Base peak exact m/z (100% intensity). */
  readonly base_peak_mz: number;
  /** Optional FWHM in Da used to render the simulated Gaussian mass envelope. */
  readonly fwhm_da?: number;
  /** Discrete isotopologue stick peaks. */
  readonly peaks: readonly IsotopePeakDto[];
  /** Optional pre-sampled Gaussian envelope points; synthesized locally if omitted. */
  readonly envelope?: readonly IsotopeEnvelopePointDto[];
}

export interface IsotopeSparklineProps {
  /** Med-chem physchem descriptors (null when empty or not yet computed). */
  readonly descriptors: PhyschemDescriptorsDto | null;
  /** High-resolution ESI isotope pattern for the active adduct. */
  readonly isotopePattern: IsotopePatternDto | null;
  /** Currently selected ESI adduct. */
  readonly activeAdduct: EsiAdduct;
  /** Invoked when the user switches the active ESI adduct pill. */
  readonly onChangeAdduct: (adduct: EsiAdduct) => void;
  /** Optional explicit offline IUPAC name override (falls back to descriptors?.iupac_name). */
  readonly iupacName?: string | null;
  /** Optional callback invoked after copying the IUPAC name. */
  readonly onCopyIupac?: (name: string) => void;
  /** Optional callback when clicking an alert or pKa chip linked to canvas atoms. */
  readonly onFocusAtoms?: (atomIds: readonly string[]) => void;
  /** True while backend computation is in progress. */
  readonly loading?: boolean;
  /** True when the canvas contains zero atoms. */
  readonly empty?: boolean;
  /** Initial expanded state for the collapsible pKa chip drawer (default: true). */
  readonly defaultPkaExpanded?: boolean;
  /** When true, omits the outer `.inspector-section` chrome to avoid double-nested borders/padding. */
  readonly embedded?: boolean;
}

// ============================================================================
// Constants & Pure Chemistry/Geometry Helpers
// ============================================================================

const ADDUCT_OPTIONS: readonly { readonly id: EsiAdduct; readonly label: string; readonly polarity: "+" | "-" }[] = [
  { id: "M+H", label: "[M+H]⁺", polarity: "+" },
  { id: "M+Na", label: "[M+Na]⁺", polarity: "+" },
  { id: "M-H", label: "[M−H]⁻", polarity: "-" },
  { id: "M+Cl", label: "[M+Cl]⁻", polarity: "-" },
];

export function formatAdductLabel(adduct: EsiAdduct): string {
  switch (adduct) {
    case "M+H":
      return "[M+H]⁺";
    case "M+Na":
      return "[M+Na]⁺";
    case "M-H":
      return "[M−H]⁻";
    case "M+Cl":
      return "[M+Cl]⁻";
  }
}

interface NormalizedPeak {
  readonly mz: number;
  readonly relIntensity: number;
  readonly label: string;
  readonly shortLabel: string;
  readonly isBase: boolean;
}

function normalizePeaks(pattern: IsotopePatternDto): readonly NormalizedPeak[] {
  const valid = pattern.peaks
    .filter((p) => Number.isFinite(p.mz) && Number.isFinite(p.rel_intensity) && p.rel_intensity > 0)
    .slice()
    .sort((a, b) => a.mz - b.mz);

  if (valid.length === 0) return [];

  let maxRaw = 0;
  for (const p of valid) {
    if (p.rel_intensity > maxRaw) maxRaw = p.rel_intensity;
  }
  const scale = maxRaw > 0 && maxRaw <= 1.0001 ? 100 : 1;

  let baseIdx = 0;
  let baseVal = -1;
  const scaled = valid.map((p, idx) => {
    const intensity = Math.min(100, Math.max(0, p.rel_intensity * scale));
    if (intensity > baseVal) {
      baseVal = intensity;
      baseIdx = idx;
    }
    return { peak: p, intensity };
  });

  const monoMz = Number.isFinite(pattern.monoisotopic_mz)
    ? pattern.monoisotopic_mz
    : (scaled[0]?.peak.mz ?? 0);

  return scaled.map((entry, idx) => {
    const offset =
      entry.peak.nominal_offset !== undefined && Number.isFinite(entry.peak.nominal_offset)
        ? Math.max(0, Math.round(entry.peak.nominal_offset))
        : Math.max(0, Math.round(entry.peak.mz - monoMz));
    const defaultLabel = offset === 0 ? "M" : `M+${offset}`;
    const label = entry.peak.label?.trim() ? entry.peak.label.trim() : defaultLabel;
    const shortLabel = label === "M" ? "M" : label.startsWith("M+") ? `+${label.slice(2)}` : label;
    return {
      mz: entry.peak.mz,
      relIntensity: entry.intensity,
      label,
      shortLabel,
      isBase: idx === baseIdx,
    };
  });
}

/**
 * Synthesizes a smooth Gaussian mass envelope from discrete isotopologue peaks
 * when the backend does not supply pre-sampled profile coordinates.
 */
export function synthesizeGaussianEnvelope(
  peaks: readonly IsotopePeakDto[],
  fwhmDa?: number,
): readonly IsotopeEnvelopePointDto[] {
  const sorted = peaks
    .filter((p) => Number.isFinite(p.mz) && Number.isFinite(p.rel_intensity) && p.rel_intensity > 0)
    .slice()
    .sort((a, b) => a.mz - b.mz);

  if (sorted.length === 0) return [];

  let maxRaw = 0;
  for (const p of sorted) {
    if (p.rel_intensity > maxRaw) maxRaw = p.rel_intensity;
  }
  const scale = maxRaw > 0 && maxRaw <= 1.0001 ? 100 : 1;

  const first = sorted[0];
  const last = sorted[sorted.length - 1];
  if (!first || !last) return [];

  const span = Math.max(1, last.mz - first.mz);
  // Visual FWHM tuned so narrow high-res peaks still read smoothly as a Gaussian profile in a 248px sparkline.
  const effectiveFwhm =
    fwhmDa !== undefined && Number.isFinite(fwhmDa) && fwhmDa > 0
      ? Math.max(fwhmDa, span * 0.028)
      : Math.max(0.14, Math.min(0.28, span * 0.045));
  const sigma = effectiveFwhm / 2.35482;
  const invTwoSigmaSq = 1 / (2 * sigma * sigma);

  const pad = Math.max(0.45, effectiveFwhm * 2.4);
  const mzMin = first.mz - pad;
  const mzMax = last.mz + pad;
  const sampleCount = 156;
  const step = (mzMax - mzMin) / (sampleCount - 1);

  const pts: IsotopeEnvelopePointDto[] = [];
  let maxEnv = 0;
  for (let i = 0; i < sampleCount; i++) {
    const mz = mzMin + i * step;
    let sum = 0;
    for (const p of sorted) {
      const dm = mz - p.mz;
      if (Math.abs(dm) > sigma * 4.5) continue;
      sum += p.rel_intensity * scale * Math.exp(-dm * dm * invTwoSigmaSq);
    }
    if (sum > maxEnv) maxEnv = sum;
    pts.push({ mz, intensity: sum });
  }

  if (maxEnv <= 0) return pts;
  const targetMax = Math.min(100, maxRaw * scale);
  const norm = targetMax / maxEnv;
  return pts.map((pt) => ({
    mz: pt.mz,
    intensity: pt.intensity * norm,
  }));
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

function formatNum(value: number, digits: number): string {
  return Number.isFinite(value) ? value.toFixed(digits) : "—";
}

// ============================================================================
// Scoped Archival / Obsidian-Crimson Styles (Injected Once, Zero app.css Edits)
// ============================================================================

const STYLE_ID = "bondsmith-isotope-sparkline-styles";

const COMPONENT_STYLES = `
.bs-iso-root {
  display: flex;
  flex-direction: column;
  gap: 10px;
  min-width: 0;
  max-width: 100%;
  overflow: hidden;
}

.bs-iso-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  min-width: 0;
}

.bs-iso-title {
  font-size: 10.5px;
  font-weight: 600;
  letter-spacing: 0.04em;
  text-transform: uppercase;
  color: var(--ink-muted);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-iso-pills {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  flex-shrink: 0;
}

.bs-iso-pill {
  display: inline-flex;
  align-items: center;
  gap: 3px;
  padding: 2px 6px;
  border-radius: 999px;
  font-size: 10px;
  font-weight: 600;
  line-height: 1.3;
  letter-spacing: 0.01em;
  white-space: nowrap;
  border: 1px solid transparent;
  font-variant-numeric: tabular-nums;
}

.bs-iso-pill.is-pass {
  color: var(--ok);
  background: color-mix(in srgb, var(--ok) 12%, transparent);
  border-color: color-mix(in srgb, var(--ok) 30%, transparent);
}

.bs-iso-pill.is-warn {
  color: var(--lint-warning);
  background: var(--lint-warning-bg);
  border-color: color-mix(in srgb, var(--lint-warning) 35%, transparent);
}

.bs-iso-metric-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 5px;
  min-width: 0;
}

.bs-iso-metric {
  display: flex;
  flex-direction: column;
  gap: 2px;
  padding: 5px 6px;
  border-radius: 7px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  min-width: 0;
  overflow: hidden;
}

.bs-iso-metric.is-flagged {
  border-color: color-mix(in srgb, var(--lint-warning) 45%, var(--border-subtle));
}

.bs-iso-metric-label {
  font-size: 9.5px;
  font-weight: 600;
  letter-spacing: 0.03em;
  color: var(--ink-muted);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-iso-metric-value {
  font-family: var(--font-mono);
  font-variant-numeric: tabular-nums;
  font-size: 11.5px;
  font-weight: 500;
  color: var(--ink-primary);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
  line-height: 1.25;
}

.bs-iso-metric.is-flagged .bs-iso-metric-value {
  color: var(--lint-warning);
}

.bs-iso-metric-unit {
  font-size: 9.5px;
  color: var(--ink-muted);
  margin-left: 1px;
}

.bs-iso-qed-track {
  height: 2px;
  width: 100%;
  border-radius: 2px;
  background: var(--border-subtle);
  overflow: hidden;
  margin-top: 1px;
}

.bs-iso-qed-fill {
  height: 100%;
  border-radius: 2px;
  transition: width 160ms ease;
}

.bs-iso-iupac {
  display: flex;
  align-items: flex-start;
  gap: 6px;
  padding: 5px 7px;
  border-radius: 7px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  min-width: 0;
}

.bs-iso-iupac-tag {
  font-size: 9px;
  font-weight: 700;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-muted);
  padding-top: 2px;
  flex-shrink: 0;
}

.bs-iso-iupac-text {
  flex: 1;
  min-width: 0;
  font-family: var(--font-chem);
  font-size: 11px;
  line-height: 1.35;
  color: var(--ink-primary);
  overflow-wrap: anywhere;
  display: -webkit-box;
  -webkit-line-clamp: 2;
  -webkit-box-orient: vertical;
  overflow: hidden;
  user-select: text;
}

.bs-iso-copy-btn {
  flex-shrink: 0;
  display: inline-flex;
  align-items: center;
  gap: 3px;
  padding: 2px 6px;
  border-radius: 5px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  font-size: 10px;
  font-weight: 500;
  line-height: 1.35;
  cursor: pointer;
  transition: background 110ms ease, color 110ms ease, border-color 110ms ease;
}

.bs-iso-copy-btn:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-iso-copy-btn.is-copied {
  border-color: color-mix(in srgb, var(--ok) 45%, transparent);
  color: var(--ok);
  background: color-mix(in srgb, var(--ok) 10%, transparent);
}

.bs-iso-disclosure {
  display: flex;
  flex-direction: column;
  gap: 5px;
  min-width: 0;
}

.bs-iso-disclosure-btn {
  width: 100%;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  padding: 3px 2px;
  border: none;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 10.5px;
  font-weight: 600;
  cursor: pointer;
  text-align: left;
}

.bs-iso-disclosure-btn:hover {
  color: var(--ink-primary);
}

.bs-iso-pka-list {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
  min-width: 0;
}

.bs-iso-pka-chip {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  max-width: 100%;
  padding: 2px 7px;
  border-radius: 5px;
  font-size: 10.5px;
  font-weight: 500;
  line-height: 1.35;
  font-variant-numeric: tabular-nums;
  border: 1px solid transparent;
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
}

.bs-iso-pka-chip.is-interactive {
  cursor: pointer;
}

.bs-iso-pka-chip.is-acidic {
  background: var(--accent-tint);
  color: var(--accent-ink);
  border-color: color-mix(in srgb, var(--accent) 26%, transparent);
}

.bs-iso-pka-chip.is-basic {
  background: var(--info-bg);
  color: var(--info-ink);
  border-color: color-mix(in srgb, var(--info-ink) 26%, transparent);
}

.bs-iso-pka-val {
  font-family: var(--font-mono);
  font-weight: 600;
}

.bs-iso-alert-box {
  display: flex;
  flex-direction: column;
  gap: 5px;
  padding: 6px 8px;
  border-radius: 7px;
  background: var(--lint-warning-bg);
  border: 1px solid color-mix(in srgb, var(--lint-warning) 30%, transparent);
  border-left: 3px solid var(--lint-warning);
  min-width: 0;
}

.bs-iso-alert-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  font-size: 10.5px;
  font-weight: 600;
  color: var(--lint-warning);
}

.bs-iso-alert-item {
  display: flex;
  flex-direction: column;
  gap: 1px;
  padding: 3px 4px;
  border-radius: 4px;
  border: none;
  background: transparent;
  text-align: left;
  width: 100%;
  min-width: 0;
}

.bs-iso-alert-item.is-interactive {
  cursor: pointer;
}

.bs-iso-alert-item.is-interactive:hover {
  background: color-mix(in srgb, var(--lint-warning) 10%, transparent);
}

.bs-iso-alert-name {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-primary);
  display: flex;
  align-items: center;
  gap: 5px;
  min-width: 0;
}

.bs-iso-alert-family {
  font-family: var(--font-mono);
  font-size: 9px;
  padding: 0 4px;
  border-radius: 3px;
  background: color-mix(in srgb, var(--lint-warning) 18%, transparent);
  color: var(--lint-warning);
  flex-shrink: 0;
}

.bs-iso-alert-desc {
  font-size: 10.5px;
  line-height: 1.35;
  color: var(--ink-secondary);
  overflow-wrap: anywhere;
}

.bs-iso-divider {
  height: 1px;
  background: var(--border-subtle);
  margin: 1px 0;
}

.bs-iso-adducts {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 2px;
  padding: 2px;
  border-radius: 7px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
}

.bs-iso-adduct-btn {
  border: none;
  background: transparent;
  color: var(--ink-secondary);
  border-radius: 5px;
  padding: 4px 2px;
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 500;
  line-height: 1.1;
  cursor: pointer;
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
  transition: background 100ms ease, color 100ms ease;
}

.bs-iso-adduct-btn:hover {
  color: var(--ink-primary);
}

.bs-iso-adduct-btn.is-active {
  background: var(--bg-elevated);
  color: var(--accent-ink);
  font-weight: 600;
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.1);
}

.bs-iso-chart-card {
  display: flex;
  flex-direction: column;
  gap: 4px;
  padding: 7px 8px 6px;
  border-radius: 8px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  min-width: 0;
  overflow: hidden;
}

.bs-iso-readout {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  min-height: 18px;
  min-width: 0;
  font-variant-numeric: tabular-nums;
}

.bs-iso-readout-left {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  min-width: 0;
  overflow: hidden;
}

.bs-iso-peak-tag {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  padding: 1px 4px;
  border-radius: 4px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  flex-shrink: 0;
}

.bs-iso-peak-mz {
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-primary);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-iso-peak-rel {
  font-family: var(--font-mono);
  font-size: 10.5px;
  font-weight: 500;
  color: var(--ink-secondary);
  white-space: nowrap;
  flex-shrink: 0;
}

.bs-iso-svg {
  display: block;
  width: 100%;
  height: auto;
  overflow: visible;
  outline: none;
  border-radius: 4px;
}

.bs-iso-svg:focus-visible {
  box-shadow: 0 0 0 1.5px var(--selection);
}

.bs-iso-chart-foot {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  font-family: var(--font-mono);
  font-size: 9.5px;
  color: var(--ink-muted);
  font-variant-numeric: tabular-nums;
}

.bs-iso-caption {
  margin: 0;
  font-size: 11px;
  line-height: 1.4;
  color: var(--ink-muted);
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

export const IsotopeSparkline: React.FC<IsotopeSparklineProps> = React.memo(
  ({
    descriptors,
    isotopePattern,
    activeAdduct,
    onChangeAdduct,
    iupacName,
    onCopyIupac,
    onFocusAtoms,
    loading = false,
    empty = false,
    defaultPkaExpanded = true,
    embedded = false,
  }) => {
    useLayoutEffect(() => {
      ensureStyles();
    }, []);

    const gradientId = useId();
    const [pkaExpanded, setPkaExpanded] = useState<boolean>(defaultPkaExpanded);
    const [alertsExpanded, setAlertsExpanded] = useState<boolean>(false);
    const [copiedIupac, setCopiedIupac] = useState<boolean>(false);
    const [hoveredPeakIdx, setHoveredPeakIdx] = useState<number | null>(null);
    const copyTimerRef = useRef<number | null>(null);

    useEffect(() => {
      return () => {
        if (copyTimerRef.current !== null) {
          window.clearTimeout(copyTimerRef.current);
        }
      };
    }, []);

    // Reset hovered peak cleanly when the adduct or pattern changes.
    useEffect(() => {
      setHoveredPeakIdx(null);
    }, [activeAdduct, isotopePattern?.monoisotopic_mz, isotopePattern?.peaks.length]);

    const resolvedIupac = (iupacName ?? descriptors?.iupac_name ?? "").trim();

    const handleCopyIupac = useCallback(async (): Promise<void> => {
      if (!resolvedIupac) return;
      const ok = await copyTextSafe(resolvedIupac);
      if (ok) {
        setCopiedIupac(true);
        onCopyIupac?.(resolvedIupac);
        if (copyTimerRef.current !== null) {
          window.clearTimeout(copyTimerRef.current);
        }
        copyTimerRef.current = window.setTimeout(() => {
          setCopiedIupac(false);
          copyTimerRef.current = null;
        }, 1600);
      }
    }, [resolvedIupac, onCopyIupac]);

    // Precompute normalized peaks, Gaussian envelope, and SVG coordinates.
    const chartData = useMemo(() => {
      if (!isotopePattern) return null;
      const peaks = normalizePeaks(isotopePattern);
      if (peaks.length === 0) return null;

      const envelope =
        isotopePattern.envelope && isotopePattern.envelope.length >= 2
          ? isotopePattern.envelope
          : synthesizeGaussianEnvelope(isotopePattern.peaks, isotopePattern.fwhm_da);

      const firstPeak = peaks[0];
      const lastPeak = peaks[peaks.length - 1];
      if (!firstPeak || !lastPeak) return null;

      let mzMin = firstPeak.mz;
      let mzMax = lastPeak.mz;
      for (const pt of envelope) {
        if (pt.mz < mzMin) mzMin = pt.mz;
        if (pt.mz > mzMax) mzMax = pt.mz;
      }

      if (mzMax - mzMin < 0.8) {
        const mid = (mzMin + mzMax) / 2;
        mzMin = mid - 0.9;
        mzMax = mid + 0.9;
      } else {
        const margin = (mzMax - mzMin) * 0.04;
        mzMin -= margin;
        mzMax += margin;
      }

      const vbW = 248;
      const vbH = 88;
      const padL = 6;
      const padR = 6;
      const padT = 15;
      const padB = 16;
      const plotW = vbW - padL - padR;
      const plotH = vbH - padT - padB;
      const baseY = padT + plotH;

      const xOf = (mz: number): number => padL + ((mz - mzMin) / (mzMax - mzMin)) * plotW;
      const yOf = (rel: number): number => baseY - (Math.max(0, Math.min(100, rel)) / 100) * plotH;

      // Build smooth envelope stroke & closed area fill paths.
      let lineD = "";
      let areaD = "";
      if (envelope.length >= 2) {
        const coords = envelope.map((pt) => ({
          x: xOf(pt.mz),
          y: yOf(pt.intensity),
        }));
        const firstCoord = coords[0];
        const lastCoord = coords[coords.length - 1];
        if (firstCoord && lastCoord) {
          const segments = coords
            .map((c, idx) => `${idx === 0 ? "M" : "L"}${c.x.toFixed(2)},${c.y.toFixed(2)}`)
            .join(" ");
          lineD = segments;
          areaD = `${segments} L${lastCoord.x.toFixed(2)},${baseY.toFixed(2)} L${firstCoord.x.toFixed(2)},${baseY.toFixed(2)} Z`;
        }
      }

      const positionedPeaks = peaks.map((p, idx) => ({
        ...p,
        idx,
        x: xOf(p.mz),
        y: yOf(p.relIntensity),
      }));

      // Compute generous Voronoi hit columns around each peak so pointer hovering is effortless.
      const hitRects = positionedPeaks.map((p, idx) => {
        const prev = positionedPeaks[idx - 1];
        const next = positionedPeaks[idx + 1];
        const left = prev ? (prev.x + p.x) / 2 : padL;
        const right = next ? (p.x + next.x) / 2 : vbW - padR;
        return {
          idx,
          x: left,
          width: Math.max(4, right - left),
        };
      });

      const basePeakIdx = positionedPeaks.findIndex((p) => p.isBase);

      return {
        vbW,
        vbH,
        padL,
        padR,
        padT,
        baseY,
        plotH,
        mzMin,
        mzMax,
        lineD,
        areaD,
        peaks: positionedPeaks,
        hitRects,
        basePeakIdx: basePeakIdx >= 0 ? basePeakIdx : 0,
      };
    }, [isotopePattern]);

    const activePeak = useMemo(() => {
      if (!chartData) return null;
      const idx = hoveredPeakIdx ?? chartData.basePeakIdx;
      return chartData.peaks[idx] ?? chartData.peaks[0] ?? null;
    }, [chartData, hoveredPeakIdx]);

    const handleSvgKeyDown = useCallback(
      (e: React.KeyboardEvent<SVGSVGElement>): void => {
        if (!chartData || chartData.peaks.length === 0) return;
        const count = chartData.peaks.length;
        const current = hoveredPeakIdx ?? chartData.basePeakIdx;
        if (e.key === "ArrowRight") {
          e.preventDefault();
          setHoveredPeakIdx((current + 1) % count);
        } else if (e.key === "ArrowLeft") {
          e.preventDefault();
          setHoveredPeakIdx((current - 1 + count) % count);
        } else if (e.key === "Escape") {
          e.preventDefault();
          setHoveredPeakIdx(null);
        }
      },
      [chartData, hoveredPeakIdx],
    );

    // Determine which peak labels fit without colliding horizontally.
    const visibleLabelIndices = useMemo(() => {
      const indices = new Set<number>();
      if (!chartData) return indices;

      // Always prioritize the actively hovered peak, then M, then peaks by intensity.
      const priority = chartData.peaks
        .map((p) => p.idx)
        .sort((a, b) => {
          if (a === hoveredPeakIdx) return -1;
          if (b === hoveredPeakIdx) return 1;
          const pa = chartData.peaks[a];
          const pb = chartData.peaks[b];
          if (!pa || !pb) return 0;
          if (pa.label === "M" && pb.label !== "M") return -1;
          if (pb.label === "M" && pa.label !== "M") return 1;
          return pb.relIntensity - pa.relIntensity;
        });

      const placedX: number[] = [];
      for (const idx of priority) {
        const pk = chartData.peaks[idx];
        if (!pk) continue;
        if (idx !== hoveredPeakIdx && pk.label !== "M" && pk.relIntensity < 4) continue;
        const collides = placedX.some((px) => Math.abs(px - pk.x) < 20);
        if (!collides) {
          indices.add(idx);
          placedX.push(pk.x);
        }
      }
      return indices;
    }, [chartData, hoveredPeakIdx]);

    const qedColor =
      descriptors && descriptors.qed >= 0.67
        ? "var(--ok)"
        : descriptors && descriptors.qed >= 0.4
          ? "var(--lint-warning)"
          : "var(--accent)";

    const lipinskiWarn = descriptors ? descriptors.lipinski_violations > 0 : false;
    const lipinskiLabel = descriptors
      ? descriptors.lipinski_violations === 0
        ? "Ro5 Pass"
        : `Ro5 ${descriptors.lipinski_violations} viol.`
      : "";
    const lipinskiTitle = descriptors
      ? `Lipinski Rule of 5 (MW ≤ 500, cLogP ≤ 5, HBD ≤ 5, HBA ≤ 10) — ${descriptors.lipinski_violations} violation${descriptors.lipinski_violations === 1 ? "" : "s"}${descriptors.mw !== undefined ? `, MW ${descriptors.mw.toFixed(1)}` : ""}`
      : "";

    const veberLabel = descriptors ? (descriptors.veber_pass ? "Veber Pass" : "Veber Warn") : "";
    const veberTitle = descriptors
      ? `Veber oral bioavailability (TPSA ≤ 140 Å², RotB ≤ 10) — TPSA ${formatNum(descriptors.tpsa, 1)} Å², RotB ${descriptors.rot_bonds}`
      : "";

    const pkaList = descriptors?.pka_estimates ?? [];
    const alerts = descriptors?.structural_alerts ?? [];
    const visibleAlerts = alertsExpanded ? alerts : alerts.slice(0, 2);

    const RootTag = embedded ? "div" : "section";

    return (
      <RootTag
        className={embedded ? "bs-iso-root" : "inspector-section bs-iso-root"}
        aria-label={embedded ? undefined : "Med-Chem Scorecard and ESI Isotope Pattern"}
      >
        {/* ----------------------------------------------------------------
            1. Med-Chem Physchem Scorecard
           ---------------------------------------------------------------- */}
        <div className="bs-iso-head">
          <div className="bs-iso-title">Med-Chem Scorecard</div>
          {descriptors && !empty && (
            <div className="bs-iso-pills">
              <span
                className={`bs-iso-pill ${lipinskiWarn ? "is-warn" : "is-pass"}`}
                title={lipinskiTitle}
              >
                {lipinskiLabel}
              </span>
              <span
                className={`bs-iso-pill ${descriptors.veber_pass ? "is-pass" : "is-warn"}`}
                title={veberTitle}
              >
                {veberLabel}
              </span>
            </div>
          )}
        </div>

        {empty ? (
          <p className="bs-iso-caption">
            Draw a molecule to inspect physchem descriptors, pKa, structural alerts, and high-res ESI isotope patterns.
          </p>
        ) : !descriptors ? (
          <p className="bs-iso-caption">
            {loading ? "Computing med-chem descriptors…" : "Descriptors unavailable for current canvas."}
          </p>
        ) : (
          <>
            <div className="bs-iso-metric-grid" role="list" aria-label="Physicochemical descriptors">
              <div
                className={`bs-iso-metric ${descriptors.clogp > 5 ? "is-flagged" : ""}`}
                role="listitem"
                title="Calculated octanol-water partition coefficient (Ro5 target ≤ 5.0)"
              >
                <span className="bs-iso-metric-label">cLogP</span>
                <span className="bs-iso-metric-value">{formatNum(descriptors.clogp, 2)}</span>
              </div>

              <div
                className={`bs-iso-metric ${descriptors.tpsa > 140 ? "is-flagged" : ""}`}
                role="listitem"
                title="Topological Polar Surface Area (Veber target ≤ 140 Å²)"
              >
                <span className="bs-iso-metric-label">TPSA</span>
                <span className="bs-iso-metric-value">
                  {formatNum(descriptors.tpsa, 1)}
                  <span className="bs-iso-metric-unit">Å²</span>
                </span>
              </div>

              <div
                className={`bs-iso-metric ${descriptors.hbd > 5 || descriptors.hba > 10 ? "is-flagged" : ""}`}
                role="listitem"
                title={`Hydrogen-bond donors: ${descriptors.hbd} (≤ 5) · acceptors: ${descriptors.hba} (≤ 10)`}
              >
                <span className="bs-iso-metric-label">HBD / HBA</span>
                <span className="bs-iso-metric-value">
                  {descriptors.hbd} / {descriptors.hba}
                </span>
              </div>

              <div
                className={`bs-iso-metric ${descriptors.rot_bonds > 10 ? "is-flagged" : ""}`}
                role="listitem"
                title="Rotatable bonds (Veber target ≤ 10)"
              >
                <span className="bs-iso-metric-label">RotB</span>
                <span className="bs-iso-metric-value">{descriptors.rot_bonds}</span>
              </div>

              <div
                className="bs-iso-metric"
                role="listitem"
                title="Fraction of sp³ hybridized carbons (3D character)"
              >
                <span className="bs-iso-metric-label">Fsp³</span>
                <span className="bs-iso-metric-value">{formatNum(descriptors.fsp3, 2)}</span>
              </div>

              <div
                className="bs-iso-metric"
                role="listitem"
                title="Quantitative Estimate of Drug-likeness (0.00 – 1.00)"
              >
                <span className="bs-iso-metric-label">QED</span>
                <span className="bs-iso-metric-value">{formatNum(descriptors.qed, 2)}</span>
                <div className="bs-iso-qed-track" aria-hidden="true">
                  <div
                    className="bs-iso-qed-fill"
                    style={{
                      width: `${Math.max(0, Math.min(100, descriptors.qed * 100)).toFixed(1)}%`,
                      background: qedColor,
                    }}
                  />
                </div>
              </div>
            </div>

            {resolvedIupac && (
              <div className="bs-iso-iupac" title={resolvedIupac}>
                <span className="bs-iso-iupac-tag">IUPAC</span>
                <span className="bs-iso-iupac-text">{resolvedIupac}</span>
                <button
                  type="button"
                  className={`bs-iso-copy-btn ${copiedIupac ? "is-copied" : ""}`}
                  onClick={() => void handleCopyIupac()}
                  aria-label="Copy offline IUPAC name"
                >
                  {copiedIupac ? "✓ Copied" : "Copy"}
                </button>
              </div>
            )}

            {pkaList.length > 0 && (
              <div className="bs-iso-disclosure">
                <button
                  type="button"
                  className="bs-iso-disclosure-btn"
                  aria-expanded={pkaExpanded}
                  onClick={() => setPkaExpanded((v) => !v)}
                >
                  <span>pKa Estimates ({pkaList.length})</span>
                  <span aria-hidden="true">{pkaExpanded ? "▾" : "▸"}</span>
                </button>
                {pkaExpanded && (
                  <div className="bs-iso-pka-list">
                    {pkaList.map((est, idx) => {
                      const canFocus = Boolean(onFocusAtoms && est.atom_id);
                      const label = `${est.kind === "acidic" ? "Acidic" : "Basic"} pKa ~${formatNum(est.value, 1)}`;
                      const tooltip = est.group ? `${est.group} (${label})` : label;
                      return canFocus ? (
                        <button
                          key={`${est.kind}-${est.group}-${idx}`}
                          type="button"
                          className={`bs-iso-pka-chip is-${est.kind} is-interactive`}
                          title={tooltip}
                          onClick={() => {
                            if (est.atom_id) onFocusAtoms?.([est.atom_id]);
                          }}
                        >
                          <span>{est.kind === "acidic" ? "Acidic" : "Basic"} pKa</span>
                          <span className="bs-iso-pka-val">~{formatNum(est.value, 1)}</span>
                        </button>
                      ) : (
                        <span
                          key={`${est.kind}-${est.group}-${idx}`}
                          className={`bs-iso-pka-chip is-${est.kind}`}
                          title={tooltip}
                        >
                          <span>{est.kind === "acidic" ? "Acidic" : "Basic"} pKa</span>
                          <span className="bs-iso-pka-val">~{formatNum(est.value, 1)}</span>
                        </span>
                      );
                    })}
                  </div>
                )}
              </div>
            )}

            {alerts.length > 0 && (
              <div className="bs-iso-alert-box" role="region" aria-label="Structural alerts">
                <div className="bs-iso-alert-head">
                  <span>⚠ Structural Alerts ({alerts.length})</span>
                  {alerts.length > 2 && (
                    <button
                      type="button"
                      className="mini-link-btn"
                      onClick={() => setAlertsExpanded((v) => !v)}
                    >
                      {alertsExpanded ? "Less" : `+${alerts.length - 2} more`}
                    </button>
                  )}
                </div>
                {visibleAlerts.map((alert) => {
                  const hasAtoms = Boolean(onFocusAtoms && alert.atom_ids && alert.atom_ids.length > 0);
                  return (
                    <button
                      key={alert.id}
                      type="button"
                      disabled={!hasAtoms}
                      className={`bs-iso-alert-item ${hasAtoms ? "is-interactive" : ""}`}
                      onClick={() => {
                        if (alert.atom_ids && alert.atom_ids.length > 0) {
                          onFocusAtoms?.(alert.atom_ids);
                        }
                      }}
                    >
                      <span className="bs-iso-alert-name">
                        <span className="bs-iso-alert-family">{alert.family}</span>
                        <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                          {alert.name}
                        </span>
                      </span>
                      {alert.description && <span className="bs-iso-alert-desc">{alert.description}</span>}
                    </button>
                  );
                })}
              </div>
            )}
          </>
        )}

        {/* ----------------------------------------------------------------
            2. High-Resolution ESI Isotope Pattern Sparkline
           ---------------------------------------------------------------- */}
        <div className="bs-iso-divider" />

        <div className="bs-iso-head">
          <div className="bs-iso-title">ESI Isotope Pattern</div>
          {isotopePattern && !empty && (
            <span
              className="mono muted"
              style={{ fontSize: 10, fontVariantNumeric: "tabular-nums" }}
              title="Monoisotopic exact m/z"
            >
              M {formatNum(isotopePattern.monoisotopic_mz, 4)}
            </span>
          )}
        </div>

        <div className="bs-iso-adducts" role="radiogroup" aria-label="ESI ion adduct">
          {ADDUCT_OPTIONS.map((opt) => {
            const active = activeAdduct === opt.id;
            return (
              <button
                key={opt.id}
                type="button"
                role="radio"
                aria-checked={active}
                className={`bs-iso-adduct-btn ${active ? "is-active" : ""}`}
                onClick={() => onChangeAdduct(opt.id)}
                disabled={empty}
                title={`Simulate ${opt.label} high-resolution isotope pattern`}
              >
                {opt.label}
              </button>
            );
          })}
        </div>

        {empty ? (
          <p className="bs-iso-caption">Add atoms to simulate {formatAdductLabel(activeAdduct)} isotopologues.</p>
        ) : !chartData ? (
          <p className="bs-iso-caption">
            {loading ? `Simulating ${formatAdductLabel(activeAdduct)} envelope…` : "No isotope peaks available."}
          </p>
        ) : (
          <div className="bs-iso-chart-card">
            <div className="bs-iso-readout" aria-live="polite">
              <div className="bs-iso-readout-left">
                <span className="bs-iso-peak-tag">
                  {activePeak ? activePeak.label : "M"}
                </span>
                <span className="bs-iso-peak-mz">
                  m/z {activePeak ? formatNum(activePeak.mz, 4) : "—"}
                </span>
              </div>
              <span className="bs-iso-peak-rel">
                {activePeak ? `${formatNum(activePeak.relIntensity, 1)}%` : "—"}
              </span>
            </div>

            <svg
              className="bs-iso-svg"
              viewBox={`0 0 ${chartData.vbW} ${chartData.vbH}`}
              role="img"
              tabIndex={0}
              aria-label={
                activePeak
                  ? `${formatAdductLabel(activeAdduct)} isotope pattern. Selected peak ${activePeak.label} at m/z ${formatNum(activePeak.mz, 4)}, relative intensity ${formatNum(activePeak.relIntensity, 1)} percent. Use left and right arrow keys to inspect peaks.`
                  : `${formatAdductLabel(activeAdduct)} isotope pattern`
              }
              onMouseLeave={() => setHoveredPeakIdx(null)}
              onBlur={() => setHoveredPeakIdx(null)}
              onKeyDown={handleSvgKeyDown}
            >
              <defs>
                <linearGradient id={gradientId} x1="0" y1="0" x2="0" y2="1">
                  <stop offset="0%" stopColor="var(--accent)" stopOpacity="0.22" />
                  <stop offset="100%" stopColor="var(--accent)" stopOpacity="0.01" />
                </linearGradient>
              </defs>

              {/* Horizontal 50% and 100% hairline guides */}
              <line
                x1={chartData.padL}
                y1={chartData.padT}
                x2={chartData.vbW - chartData.padR}
                y2={chartData.padT}
                stroke="var(--border-subtle)"
                strokeWidth="0.7"
                strokeDasharray="2 2.5"
              />
              <line
                x1={chartData.padL}
                y1={chartData.padT + chartData.plotH * 0.5}
                x2={chartData.vbW - chartData.padR}
                y2={chartData.padT + chartData.plotH * 0.5}
                stroke="var(--border-subtle)"
                strokeWidth="0.7"
                strokeDasharray="2 2.5"
              />

              {/* Smooth Gaussian mass envelope */}
              {chartData.areaD && <path d={chartData.areaD} fill={`url(#${gradientId})`} />}
              {chartData.lineD && (
                <path
                  d={chartData.lineD}
                  fill="none"
                  stroke="var(--accent)"
                  strokeOpacity="0.46"
                  strokeWidth="1.05"
                  strokeLinejoin="round"
                />
              )}

              {/* Baseline axis */}
              <line
                x1={chartData.padL}
                y1={chartData.baseY}
                x2={chartData.vbW - chartData.padR}
                y2={chartData.baseY}
                stroke="var(--border-strong)"
                strokeWidth="0.9"
              />

              {/* Active peak subtle vertical crosshair */}
              {activePeak && hoveredPeakIdx !== null && (
                <line
                  x1={activePeak.x}
                  y1={chartData.padT - 2}
                  x2={activePeak.x}
                  y2={chartData.baseY}
                  stroke="var(--accent)"
                  strokeOpacity="0.22"
                  strokeWidth="1"
                  strokeDasharray="1.5 2"
                />
              )}

              {/* Crisp discrete isotopologue stick bars */}
              {chartData.peaks.map((pk) => {
                const isSelected = activePeak?.idx === pk.idx && hoveredPeakIdx !== null;
                const isBaseHighlight = hoveredPeakIdx === null && pk.isBase;
                const strokeColor =
                  isSelected || isBaseHighlight ? "var(--accent)" : "var(--ink-primary)";
                const strokeWidth = isSelected ? 2.4 : pk.isBase ? 1.85 : 1.45;
                const opacity =
                  hoveredPeakIdx !== null && !isSelected ? 0.52 : pk.relIntensity < 1 ? 0.65 : 0.94;
                const showLabel = visibleLabelIndices.has(pk.idx);
                const labelY = Math.max(9.5, pk.y - 4);

                return (
                  <g key={`${pk.label}-${pk.idx}`}>
                    <line
                      x1={pk.x}
                      y1={chartData.baseY}
                      x2={pk.x}
                      y2={pk.y}
                      stroke={strokeColor}
                      strokeWidth={strokeWidth}
                      strokeOpacity={opacity}
                      strokeLinecap="butt"
                    />
                    {isSelected && (
                      <circle
                        cx={pk.x}
                        cy={pk.y}
                        r="2.4"
                        fill="var(--accent)"
                        stroke="var(--bg-elevated)"
                        strokeWidth="1"
                      />
                    )}
                    {showLabel && (
                      <text
                        x={pk.x}
                        y={labelY}
                        textAnchor="middle"
                        fill={isSelected ? "var(--accent-ink)" : "var(--ink-muted)"}
                        fontFamily="var(--font-mono)"
                        fontSize="8.5"
                        fontWeight={isSelected ? 700 : 500}
                        style={{ pointerEvents: "none", userSelect: "none" }}
                      >
                        {pk.shortLabel}
                      </text>
                    )}
                  </g>
                );
              })}

              {/* X-axis m/z range ticks */}
              <text
                x={chartData.padL}
                y={chartData.vbH - 3}
                textAnchor="start"
                fill="var(--ink-muted)"
                fontFamily="var(--font-mono)"
                fontSize="8"
              >
                {chartData.mzMin.toFixed(1)}
              </text>
              <text
                x={chartData.vbW / 2}
                y={chartData.vbH - 3}
                textAnchor="middle"
                fill="var(--ink-muted)"
                fontFamily="var(--font-mono)"
                fontSize="8"
              >
                m/z
              </text>
              <text
                x={chartData.vbW - chartData.padR}
                y={chartData.vbH - 3}
                textAnchor="end"
                fill="var(--ink-muted)"
                fontFamily="var(--font-mono)"
                fontSize="8"
              >
                {chartData.mzMax.toFixed(1)}
              </text>

              {/* Generous invisible Voronoi hover targets for effortless peak inspection */}
              {chartData.hitRects.map((hit) => (
                <rect
                  key={`hit-${hit.idx}`}
                  x={hit.x}
                  y={0}
                  width={hit.width}
                  height={chartData.vbH}
                  fill="transparent"
                  style={{ cursor: "crosshair" }}
                  onMouseEnter={() => setHoveredPeakIdx(hit.idx)}
                  onClick={() => setHoveredPeakIdx(hit.idx)}
                />
              ))}
            </svg>

            <div className="bs-iso-chart-foot">
              <span>{formatAdductLabel(activeAdduct)} · {chartData.peaks.length} peaks</span>
              <span>Base {formatNum(isotopePattern?.base_peak_mz ?? activePeak?.mz ?? 0, 4)}</span>
            </div>
          </div>
        )}
      </RootTag>
    );
  },
);

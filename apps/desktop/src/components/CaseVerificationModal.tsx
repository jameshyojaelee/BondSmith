import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import type {
  CaseHmbcScoreDto,
  CaseHrmsScoreDto,
  CaseHsqcScoreDto,
  CaseNoesyScoreDto,
  CaseRefereeRequestDto,
  CaseShift1DScoreDto,
} from "../ipc/client";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

/* ------------------------------------------------------------------------------------
 * Wire DTOs (snake_case, shared contract with the Rust verification engine)
 * ---------------------------------------------------------------------------------- */

export type GateStatus = "pass" | "fail" | "skipped";

export type GateId =
  | "G01"
  | "G02"
  | "G03"
  | "G04"
  | "G05"
  | "G06"
  | "G07"
  | "G08"
  | "G09"
  | "G10"
  | "G11"
  | "G12"
  | "G13"
  | "G14"
  | "G15"
  | "G16"
  | "G17"
  | "G18"
  | "G19"
  | "G20"
  | "G21"
  | "G22"
  | "G23"
  | "G24"
  | "G25";

export type GateFamily =
  | "valence_electronic"
  | "formula_mass"
  | "ring_strain_topology"
  | "stereo_symmetry"
  | "spectral_functional";

export interface GateOutcomeDto {
  /** `G01`..`G25`. */
  readonly gate_id: GateId;
  readonly name: string;
  readonly family: GateFamily;
  readonly status: GateStatus;
  /** Plain-English reason for the status. */
  readonly message: string;
  /** Concrete fix, present when `status` is `fail`. */
  readonly remediation?: string | null;
}

export interface Gate25ReportDto {
  readonly input_smiles?: string;
  readonly canonical_smiles?: string | null;
  readonly inchikey?: string | null;
  readonly formula?: string | null;
  readonly neutral_monoisotopic_mass_da?: number | null;
  readonly used_rdkit?: boolean;
  readonly passed_count?: number;
  readonly failed_count?: number;
  readonly skipped_count?: number;
  readonly all_passed?: boolean;
  readonly outcomes: readonly GateOutcomeDto[];
}

/**
 * `case_referee.rs` serializes its 1D variants as `proton1_d` and `carbon1_d`. The
 * `proton_1d` and `carbon_1d` spellings are the ones typed in `ipc/client.ts`, so both are accepted.
 */
export type EvidenceKindDto =
  | "hrms"
  | "proton1_d"
  | "carbon1_d"
  | "proton_1d"
  | "carbon_1d"
  | "hsqc"
  | "hmbc"
  | "noesy";

export type EvidenceSupportDto = "supporting" | "neutral" | "contradicting";

export interface EvidenceCitationDto {
  readonly kind: EvidenceKindDto;
  readonly support: EvidenceSupportDto;
  readonly tag: string;
  readonly detail: string;
  readonly atom_ids?: readonly string[];
  /** Chemical shift in ppm, except for `hrms`, where this holds the observed m/z. */
  readonly observed_ppm?: number | null;
  readonly observed_secondary_ppm?: number | null;
  /** Chemical shift in ppm, except for `hrms`, where this holds the calculated m/z. */
  readonly predicted_ppm?: number | null;
  readonly bond_distance?: number | null;
  readonly distance_angstrom?: number | null;
}

/** Agreement with the 3D-conformer forward model (`forward_nmr_3d.rs`). */
export interface Forward3dScoreDto {
  readonly score: number;
  readonly shift_mae_ppm?: number | null;
  readonly coupling_mae_hz?: number | null;
}

export interface VerifiedCandidateScoreDto {
  /** 1-based rank (`1` = top candidate). */
  readonly rank: number;
  readonly id: string;
  readonly label: string;
  readonly smiles: string;
  readonly gate_report: Gate25ReportDto;
  /** Composite spectral agreement in `0..=1`. Diagnostic only when any gate failed. */
  readonly combined_score?: number | null;
  readonly hrms?: CaseHrmsScoreDto | null;
  readonly proton_1d?: CaseShift1DScoreDto | null;
  readonly carbon_13c?: CaseShift1DScoreDto | null;
  readonly hsqc?: CaseHsqcScoreDto | null;
  readonly hmbc?: CaseHmbcScoreDto | null;
  readonly noesy?: CaseNoesyScoreDto | null;
  readonly forward_3d?: Forward3dScoreDto | null;
  readonly citations: readonly EvidenceCitationDto[];
}

export interface CriticDefectDto {
  readonly candidate_id: string;
  /** Failed gate, or null when the defect is a spectral contradiction. */
  readonly gate_id?: GateId | null;
  readonly summary: string;
}

export interface RepairDirectiveDto {
  readonly candidate_id: string;
  readonly gate_id?: GateId | null;
  readonly instruction: string;
}

export interface LoopRoundRecordDto {
  /** 1-based round number. */
  readonly round: number;
  readonly candidates: readonly VerifiedCandidateScoreDto[];
  readonly defects: readonly CriticDefectDto[];
  readonly directives: readonly RepairDirectiveDto[];
}

export interface RoundEvidenceDigestDto {
  readonly round: number;
  readonly candidate_count: number;
  readonly zero_failure_count: number;
  readonly defect_count: number;
  readonly directive_count: number;
  readonly top_candidate_id?: string | null;
  readonly top_combined_score?: number | null;
  readonly top_passed_gates: number;
  readonly top_failed_gates: number;
}

export interface EvidenceTrailDto {
  readonly rounds_executed: number;
  readonly total_candidates_evaluated: number;
  readonly total_defects_identified: number;
  readonly total_directives_issued: number;
  readonly winning_candidate_id?: string | null;
  readonly winning_round?: number | null;
  readonly round_digests: readonly RoundEvidenceDigestDto[];
}

export interface CaseVerificationLoopReportDto {
  readonly rounds: readonly LoopRoundRecordDto[];
  readonly ranked_candidates: readonly VerifiedCandidateScoreDto[];
  /** Why the loop ended, in plain English. */
  readonly stop_reason?: string | null;
  readonly evidence_trail?: EvidenceTrailDto | null;
  readonly markdown_summary: string;
}

export interface CarbonMultiplicityCountsDto {
  readonly ch?: number | null;
  readonly ch2?: number | null;
  readonly ch3?: number | null;
  readonly cq?: number | null;
  readonly ch_or_ch3?: number | null;
}

export interface CaseCandidateProposalDto {
  readonly id: string;
  readonly label: string;
  readonly smiles: string;
  readonly noe_distances_3d?: ReadonlyArray<readonly [number, number, number]>;
}

/** Experimental peaks the engine scores against. `observed_hrms_mh` is the measured [M+H]+ m/z. */
export interface CaseObservedEvidenceDto
  extends Omit<CaseRefereeRequestDto, "candidates" | "hrms_tol_ppm"> {
  /** Deuterated NMR solvent (e.g. `CDCl3`, `DMSO-d6`) for solvent-peak exclusion in G18/G21-G24. */
  readonly solvent?: string | null;
  /** Explicit DEPT-135 / multiplicity-edited HSQC carbon-type counts for G20. */
  readonly observed_carbon_multiplicities?: CarbonMultiplicityCountsDto | null;
  /** Total non-exchangeable 1H integral, in protons. G19 cannot run without it. */
  readonly observed_1h_integral_total?: number | null;
  /** Allowed tolerance in protons for G19 (default 1.0). */
  readonly h1_integral_tolerance?: number | null;
  /** Measured vicinal 3J(H,H) couplings in Hz, for the 3D Karplus score. */
  readonly observed_3j_hz?: readonly number[];
  /** Expected net formal charge for G03 (default 0). */
  readonly expected_net_charge?: number | null;
  /** Permit unpaired radical electrons in G04 (default false). */
  readonly allow_radicals?: boolean;
  /** Permit disconnected multi-component SMILES in G10 (default false). */
  readonly allow_multi_component?: boolean;
  /** Require defined configuration on stereocenters and double bonds in G16 (default false). */
  readonly require_defined_stereo?: boolean;
}

export interface CaseVerificationRequestDto {
  readonly candidates: readonly CaseCandidateProposalDto[];
  readonly target_formula: string | null;
  /** Neutral monoisotopic mass in Da, not an adduct m/z. */
  readonly target_exact_mass_da: number | null;
  readonly hrms_ppm_tol: number;
  readonly max_rounds: number;
  readonly use_forward_nmr_3d: boolean;
  /** Loopback URL, or null to use the built-in 3D physics model. */
  readonly sidecar_url: string | null;
  readonly observed: CaseObservedEvidenceDto;
}

/* ------------------------------------------------------------------------------------
 * Component props
 * ---------------------------------------------------------------------------------- */

export interface CaseVerificationSeedCompound {
  readonly id: string;
  readonly label: string;
  /** Leave empty when unknown. Never substitute another compound's SMILES. */
  readonly smiles?: string | null;
  readonly noe_distances_3d?: ReadonlyArray<readonly [number, number, number]>;
}

/**
 * Edits and results survive closing and reopening within the same study, so a chemist can load a
 * candidate or jump to a peak and come back. Pass `studyId` (or a React `key`) so switching studies
 * automatically resets local state and cancels in-flight runs.
 */
export interface CaseVerificationModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  /** Active study identifier. When this changes, modal state resets and in-flight runs are ignored. */
  readonly studyId?: string;
  readonly studyCompounds: readonly CaseVerificationSeedCompound[];
  readonly defaultTargetFormula?: string | null;
  /** Neutral monoisotopic mass in Da. */
  readonly defaultTargetExactMassDa?: number | null;
  readonly observedEvidence?: CaseObservedEvidenceDto;
  /** Configured local 3D ML sidecar, if any. The backend must validate it again. */
  readonly sidecarUrl?: string | null;
  /** Whether the backend supports 3D forward NMR scoring (defaults to true). */
  readonly forward3dAvailable?: boolean;
  /** When omitted, the run button is disabled and the dialog says the engine is not connected. */
  readonly onRunVerification?: (
    req: CaseVerificationRequestDto,
    onProgress: (pct: number, stage: string) => void,
  ) => Promise<CaseVerificationLoopReportDto>;
  /** Return `false` when the user cancelled. */
  readonly onLoadOntoCanvas?: (
    candidate: CaseCandidateProposalDto,
  ) => void | boolean | Promise<void | boolean>;
  /** Never called for HRMS citations. `citation.kind` identifies the nucleus or 2D experiment. */
  readonly onFocusPpm?: (ppm: number, citation: EvidenceCitationDto) => void;
  /** Atom IDs belong to the candidate's own SMILES graph, not to the open canvas document. */
  readonly onHighlightAtom?: (atomId: string, candidate: CaseCandidateProposalDto) => void;
  /** Host clipboard. Falls back to the browser clipboard. */
  readonly onCopyMarkdown?: (markdown: string) => Promise<void>;
  /** Host save dialog. Return `false` when cancelled. Falls back to a browser download. */
  readonly onExportJson?: (filename: string, json: string) => Promise<void | boolean>;
}

/* ------------------------------------------------------------------------------------
 * Constants and pure helpers
 * ---------------------------------------------------------------------------------- */

const TOTAL_GATES = 25;
const MAX_CANDIDATES = 64;
const ROUND_CHOICES = [1, 2, 3, 4] as const;
const DEFAULT_MAX_ROUNDS = 4;
const DEFAULT_HRMS_TOL_PPM = "5";
const NO_EVIDENCE: CaseObservedEvidenceDto = {};

const GATE_FAMILIES: ReadonlyArray<{ readonly id: GateFamily; readonly label: string }> = [
  { id: "valence_electronic", label: "Valence & Electronic" },
  { id: "formula_mass", label: "Formula & Mass" },
  { id: "ring_strain_topology", label: "Ring Strain & Bredt" },
  { id: "stereo_symmetry", label: "Stereo & Symmetry" },
  { id: "spectral_functional", label: "Spectral & Functional Groups" },
];

const STATUS_META: Readonly<Record<GateStatus, { readonly icon: string; readonly label: string }>> = {
  pass: { icon: "✓", label: "Pass" },
  fail: { icon: "✕", label: "Fail" },
  skipped: { icon: "○", label: "Skipped" },
};

const SUPPORT_META: Readonly<
  Record<EvidenceSupportDto, { readonly icon: string; readonly label: string }>
> = {
  supporting: { icon: "✓", label: "Supporting" },
  contradicting: { icon: "✕", label: "Contradicting" },
  neutral: { icon: "○", label: "Neutral" },
};

const SUPPORT_ORDER: readonly EvidenceSupportDto[] = ["supporting", "contradicting", "neutral"];

type ResultTab = "ranked" | "timeline" | "evidence";

const RESULT_TABS: ReadonlyArray<{ readonly id: ResultTab; readonly label: string }> = [
  { id: "ranked", label: "Ranked Candidates" },
  { id: "timeline", label: "Repair Timeline" },
  { id: "evidence", label: "Evidence & Audit" },
];

interface CandidateRow {
  readonly key: number;
  readonly id: string;
  readonly fromStudy: boolean;
  readonly label: string;
  readonly smiles: string;
  readonly noe_distances_3d?: ReadonlyArray<readonly [number, number, number]>;
}

interface CompletedRun {
  readonly request: CaseVerificationRequestDto;
  readonly report: CaseVerificationLoopReportDto;
  readonly completedAt: string;
}

interface Notice {
  readonly tone: "ok" | "info" | "error";
  readonly text: string;
}

interface GateCounts {
  readonly passed: number;
  readonly failed: number;
  readonly skipped: number;
}

function errorMessage(err: unknown): string {
  return err instanceof Error ? err.message : String(err);
}

function plural(n: number, singular: string, pluralForm = `${singular}s`): string {
  return `${n} ${n === 1 ? singular : pluralForm}`;
}

function isFiniteNumber(v: number | null | undefined): v is number {
  return typeof v === "number" && Number.isFinite(v);
}

function countGates(report: Gate25ReportDto): GateCounts {
  let passed = 0;
  let failed = 0;
  let skipped = 0;
  for (const o of report.outcomes) {
    if (o.status === "pass") passed += 1;
    else if (o.status === "fail") failed += 1;
    else skipped += 1;
  }
  return { passed, failed, skipped };
}

const IUPAC_ELEMENTS: readonly string[] = [
  "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
  "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
  "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
  "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
  "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
  "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
  "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
  "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
  "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
  "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
  "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
  "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
];

const SYMBOL_TO_Z: ReadonlyMap<string, number> = new Map<string, number>([
  ...IUPAC_ELEMENTS.map((sym, idx): readonly [string, number] => [sym, idx + 1]),
  ["D", 1],
  ["T", 1],
]);

const MAX_FORMULA_COUNT = 4_294_967_295;
const MAX_ISOTOPE_MASS = 65_535;

function normalizeFormulaUnicode(raw: string): string {
  let out = "";
  for (const ch of raw) {
    const code = ch.charCodeAt(0);
    if (code >= 0x2080 && code <= 0x2089) {
      out += String(code - 0x2080);
    } else if (ch === "⁺") {
      out += "+";
    } else if (ch === "⁻") {
      out += "-";
    } else if (ch === "·" || ch === "•" || ch === "∙") {
      out += ".";
    } else {
      out += ch;
    }
  }
  return out;
}

/**
 * Strips trailing ionic charge syntax per fragment (`NH4+`, `C2H3O2-`, `SO4^2-`, `SO4 2-`,
 * `Ca++`, `SO4--`, `[BF4]-`, `[SO4]2-`, `[Fe(CN)6]4-`, `SO4-2`, `O4S2-`, `Fe+3`) without
 * stripping element subscript digits or allowing zero charge magnitudes.
 */
function stripTrailingCharge(s: string): string {
  const trimmed = s.trim();
  if (!trimmed) return "";

  // 1. Explicit caret charge: `SO4^2-`, `Fe^3+`, `NH4^+`, `SO4^-2`, `Fe^+3`
  const caretIdx = trimmed.lastIndexOf("^");
  if (caretIdx > 0) {
    const base = trimmed.slice(0, caretIdx);
    const suffix = trimmed.slice(caretIdx + 1);
    if (/^(?:[1-9]\d*)?[+-]$/.test(suffix) || /^[+-][1-9]\d*$/.test(suffix)) {
      return base.trim();
    }
  }

  // 2. Whitespace-delimited trailing charge: `SO4 2-`, `NH4 +`, `SO4 -2`, `Fe +3`
  const wsMatch = trimmed.match(/^(.+?)\s+((?:[1-9]\d*)?[+-]|[+-][1-9]\d*)$/);
  if (wsMatch) {
    return wsMatch[1]!.trim();
  }

  // 3. Enclosing ionic bracket with trailing charge: `[BF4]-`, `[SO4]2-`, `[Fe(CN)6]4-`, `[SO4]-2`
  if (trimmed.startsWith("[") && trimmed.length > 2 && !(trimmed[1]! >= "0" && trimmed[1]! <= "9")) {
    const bracketChargeMatch = trimmed.match(
      /^(\[[^[\]]+\])(?:[1-9]\d*[+-]|[+-][1-9]\d*|[+]+|[-]+)$/,
    );
    if (bracketChargeMatch) {
      return bracketChargeMatch[1]!;
    }
  }

  // 4. Sign-before-magnitude trailing charge: `SO4-2`, `Fe+3`, `Ca+2`
  const signFirstMatch = trimmed.match(/^(.+?[^+\-\s])[+-][1-9]\d*$/);
  if (signFirstMatch) {
    return signFirstMatch[1]!.trim();
  }

  // 5. Trailing repeated `+` or `-` runs (e.g. `Ca++`, `SO4--`, `NH4+`, `O4S2-`).
  if (trimmed.endsWith("+")) {
    return trimmed.replace(/\++$/, "").trim();
  }
  if (trimmed.endsWith("-")) {
    return trimmed.replace(/-+$/, "").trim();
  }
  return trimmed;
}

function parseFormulaCount(str: string, startPos: number): { readonly val: number; readonly nextPos: number } | null {
  let pos = startPos;
  while (pos < str.length && str[pos]! >= "0" && str[pos]! <= "9") {
    pos += 1;
  }
  if (pos === startPos) {
    return { val: 1, nextPos: pos };
  }
  const digits = str.slice(startPos, pos);
  if (digits.startsWith("0")) return null;
  const val = Number(digits);
  if (!Number.isSafeInteger(val) || val <= 0 || val > MAX_FORMULA_COUNT) return null;
  return { val, nextPos: pos };
}

function parseFormulaGroupRecursive(
  str: string,
  startPos: number,
  depth: number,
): number | null {
  if (depth > 8) return null;
  let pos = startPos;
  let parsedAny = false;

  while (pos < str.length) {
    const ch = str[pos]!;
    if (ch === ")") {
      if (depth === 0) return null;
      break;
    }
    if (ch === "(") {
      const innerEnd = parseFormulaGroupRecursive(str, pos + 1, depth + 1);
      if (innerEnd === null || innerEnd >= str.length || str[innerEnd] !== ")") return null;
      const mult = parseFormulaCount(str, innerEnd + 1);
      if (mult === null) return null;
      pos = mult.nextPos;
      parsedAny = true;
      continue;
    }
    if (ch === "[") {
      // Isotope token `[<mass><Sym>]<count>`, e.g. `[13C]`, `[15N]`, `[2H]2` (no inner count).
      pos += 1;
      const massStart = pos;
      while (pos < str.length && str[pos]! >= "0" && str[pos]! <= "9") {
        pos += 1;
      }
      if (pos === massStart) return null;
      const massStr = str.slice(massStart, pos);
      if (massStr.startsWith("0")) return null;
      const mass = Number(massStr);
      if (!Number.isSafeInteger(mass) || mass <= 0 || mass > MAX_ISOTOPE_MASS) return null;
      if (pos >= str.length || !(str[pos]! >= "A" && str[pos]! <= "Z")) return null;
      const symStart = pos;
      pos += 1;
      if (pos < str.length && str[pos]! >= "a" && str[pos]! <= "z") {
        pos += 1;
      }
      const sym = str.slice(symStart, pos);
      const z = SYMBOL_TO_Z.get(sym);
      if (z === undefined || mass < z || pos >= str.length || str[pos] !== "]") return null;
      pos += 1;
      const count = parseFormulaCount(str, pos);
      if (count === null) return null;
      pos = count.nextPos;
      parsedAny = true;
      continue;
    }
    if (ch >= "A" && ch <= "Z") {
      const symStart = pos;
      pos += 1;
      if (pos < str.length && str[pos]! >= "a" && str[pos]! <= "z") {
        const two = str.slice(symStart, pos + 1);
        if (SYMBOL_TO_Z.has(two)) {
          pos += 1;
        }
      }
      const sym = str.slice(symStart, pos);
      if (!SYMBOL_TO_Z.has(sym)) return null;
      const count = parseFormulaCount(str, pos);
      if (count === null) return null;
      pos = count.nextPos;
      parsedAny = true;
      continue;
    }
    return null;
  }

  return parsedAny ? pos : null;
}

/**
 * Aligns 1:1 with Rust `rdkit_gates.rs::parse_target_formula_composition`.
 * Normalizes Unicode subscripts (`₀-₉`), superscript signs (`⁺`/`⁻`), and salt dots (`·`/`•`/`∙`),
 * supports per-fragment charges including multivalent ionic formulas (`[SO4]2-`, `SO4-2`, `O4S2-`,
 * `[Fe(CN)6]4-`, `Fe+3`, `SO4^2-`, `Ca++`), isotope brackets (`[13C]`, `[2H]2`), integer fragment
 * multipliers (`2H2O`), and IUPAC symbols (`H`..`Og`, `D`, `T`); rejects unknown elements, salt
 * aliases, fractional multipliers, unsupported punctuation, and zero counts.
 */
export function isPlausibleFormula(formula: string): boolean {
  const norm = normalizeFormulaUnicode(formula);
  const trimmed = norm.trim();
  if (!trimmed || trimmed.length > 256) return false;

  const fragments = trimmed.split(".");
  if (fragments.length === 0) return false;

  for (const rawFrag of fragments) {
    let frag = stripTrailingCharge(rawFrag);
    // Unwrap enclosing `[...]` ionic bracket (e.g. `[BF4]-` -> `BF4`, `[Fe(CN)6]4-` -> `Fe(CN)6`)
    // only when it is not an isotope token like `[13C]` or `[13C]2H6O`.
    if (
      frag.startsWith("[") &&
      frag.endsWith("]") &&
      frag.length > 2 &&
      !(frag[1]! >= "0" && frag[1]! <= "9")
    ) {
      const inner = frag.slice(1, -1);
      if (!inner.includes("[") && !inner.includes("]")) {
        frag = inner;
      }
    }
    frag = frag.trim();
    if (!frag) return false;

    let pos = 0;
    if (frag[0]! >= "0" && frag[0]! <= "9") {
      const coef = parseFormulaCount(frag, 0);
      if (coef === null) return false;
      pos = coef.nextPos;
    }
    const endPos = parseFormulaGroupRecursive(frag, pos, 0);
    if (endPos !== frag.length) return false;
  }

  return true;
}

/**
 * Literal ASCII loopback validator matching `forward_nmr_3d.rs::validate_sidecar_url` byte-for-byte,
 * plus rejecting protocol-relative `//` segments in paths. Rejects credentials, queries, fragments,
 * backslashes, control chars, whitespace, non-ASCII/IDNA, non-canonical ports, dot segments,
 * and `:`/`[`/`]` in paths.
 */
export function isLoopbackSidecarUrl(raw: string): boolean {
  if (raw.length === 0 || raw.length > 512) return false;
  if (!raw.startsWith("http://")) return false;
  const rest = raw.slice("http://".length);
  if (rest.length === 0) return false;
  if (!/^[A-Za-z0-9._~/:[\]-]+$/.test(rest)) return false;
  const slashIdx = rest.indexOf("/");
  const authority = slashIdx === -1 ? rest : rest.slice(0, slashIdx);
  const path = slashIdx === -1 ? "/" : rest.slice(slashIdx);
  const colonIdx = authority.lastIndexOf(":");
  if (colonIdx === -1) return false;
  const host = authority.slice(0, colonIdx).toLowerCase();
  const portStr = authority.slice(colonIdx + 1);
  if (host !== "127.0.0.1" && host !== "localhost" && host !== "[::1]") return false;
  if (!/^[1-9]\d{0,4}$/.test(portStr)) return false;
  const port = Number(portStr);
  if (!Number.isInteger(port) || port < 1 || port > 65535) return false;
  if (path.startsWith("//") || path.includes("//")) return false;
  if (path.includes(":") || path.includes("[") || path.includes("]")) return false;
  if (path.split("/").some((segment) => segment === "." || segment === "..")) return false;
  return true;
}

function makeUniqueCandidateId(preferred: string, used: ReadonlySet<string>): string {
  const base = preferred.trim() || "cand_manual";
  if (!used.has(base)) return base;
  let suffix = 2;
  while (used.has(`${base}_${suffix}`)) {
    suffix += 1;
  }
  return `${base}_${suffix}`;
}

function toProposal(c: VerifiedCandidateScoreDto): CaseCandidateProposalDto {
  return { id: c.id, label: c.label, smiles: c.smiles };
}

function auditFilename(run: CompletedRun): string {
  const slug = (run.report.ranked_candidates[0]?.label ?? "")
    .replace(/[^A-Za-z0-9]+/g, "-")
    .replace(/^-+|-+$/g, "")
    .slice(0, 40);
  return `case-verification-${slug || "audit"}.json`;
}

function downloadJson(filename: string, json: string): void {
  const url = URL.createObjectURL(new Blob([json], { type: "application/json;charset=utf-8" }));
  const link = document.createElement("a");
  link.href = url;
  link.download = filename;
  try {
    document.body.appendChild(link);
    link.click();
  } finally {
    link.remove();
    window.setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
}

/** Headline for the finished run, derived from the gate outcomes rather than a summary flag. */
function describeOutcome(report: CaseVerificationLoopReportDto): { ok: boolean; text: string } {
  const top = report.ranked_candidates[0];
  if (!top) return { ok: false, text: "The engine returned no ranked candidates." };
  const { passed, failed } = countGates(top.gate_report);
  if (failed > 0) {
    return {
      ok: false,
      text: `Top-ranked ${top.label} failed ${plural(failed, "gate")}.`,
    };
  }
  if (passed === TOTAL_GATES) return { ok: true, text: `${top.label} passed all ${TOTAL_GATES} gates.` };
  return {
    ok: false,
    text: `${top.label} failed no gates, but only ${passed} of ${TOTAL_GATES} could be checked.`,
  };
}

/* ------------------------------------------------------------------------------------
 * Styles
 * ---------------------------------------------------------------------------------- */

const SCOPED_STYLES = `
.bs-cv-backdrop {
  z-index: 54;
  padding-top: 36px;
}

.bs-cv-dialog {
  --bs-cv-control-border: color-mix(in srgb, var(--ink-muted) 80%, var(--bg-elevated));
  width: 1080px;
  max-width: 96vw;
  height: min(820px, calc(100vh - 60px));
  overflow: hidden;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
  outline: none;
}

.bs-cv-dialog :is(button, input, select, [tabindex="0"], [tabindex="-1"]):focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-cv-dialog :is(button, input, select):disabled {
  opacity: 0.5;
  cursor: not-allowed;
}

.bs-cv-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-cv-head h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
}

.bs-cv-head p {
  margin: 2px 0 0;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-cv-body {
  flex: 1;
  min-height: 0;
  display: grid;
  grid-template-columns: 340px minmax(0, 1fr);
}

.bs-cv-config,
.bs-cv-results {
  min-height: 0;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 14px;
  padding: 15px 16px;
}

.bs-cv-config {
  background: var(--bg-panel);
  border-right: 1px solid var(--border-subtle);
}

.bs-cv-section {
  display: flex;
  flex-direction: column;
  gap: 8px;
}

.bs-cv-section + .bs-cv-section {
  padding-top: 13px;
  border-top: 1px solid var(--border-subtle);
}

.bs-cv-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
}

.bs-cv-section h3,
.bs-cv-stage h4,
.bs-cv-family h4 {
  margin: 0;
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-cv-note {
  margin: 0;
  font-size: 11px;
  font-weight: 400;
  line-height: 1.4;
  color: var(--ink-muted);
}

.bs-cv-error-text {
  margin: 0;
  font-size: 11px;
  line-height: 1.4;
  color: var(--lint-error);
}

.bs-cv-field-row {
  display: grid;
  grid-template-columns: minmax(0, 1.3fr) minmax(0, 1fr);
  gap: 8px;
}

.bs-cv-field {
  display: flex;
  flex-direction: column;
  gap: 4px;
  min-width: 0;
}

.bs-cv-field label,
.bs-cv-label {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-cv-input {
  width: 100%;
  min-width: 0;
  padding: 6px 9px;
  border-radius: 7px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 12px;
  outline: none;
  user-select: text;
}

.bs-cv-input::placeholder {
  color: var(--ink-muted);
  opacity: 1;
}

.bs-cv-input.is-mono {
  font-family: var(--font-mono);
  font-size: 11px;
}

.bs-cv-input[aria-invalid="true"] {
  border-color: var(--lint-error);
}

.bs-cv-segments {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 5px;
}

.bs-cv-choice {
  padding: 5px 9px;
  border-radius: 7px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
}

.bs-cv-choice.is-active {
  border-color: var(--accent);
  box-shadow: 0 0 0 1px var(--accent);
  color: var(--ink-primary);
}

.bs-cv-toggle {
  display: flex;
  align-items: flex-start;
  gap: 8px;
  padding: 8px 10px;
  border-radius: 8px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  cursor: pointer;
}

.bs-cv-toggle input {
  margin-top: 2px;
  accent-color: var(--accent);
  flex-shrink: 0;
}

.bs-cv-toggle-text {
  display: flex;
  flex-direction: column;
  gap: 1px;
  min-width: 0;
  font-size: 11.5px;
  font-weight: 600;
}

.bs-cv-url,
.bs-cv-smiles {
  font-family: var(--font-mono);
  font-size: 10.5px;
  font-weight: 400;
  color: var(--ink-secondary);
  overflow-wrap: anywhere;
  user-select: text;
}

.bs-cv-candidate {
  display: grid;
  grid-template-columns: 18px minmax(0, 1fr) 26px;
  gap: 5px 6px;
  align-items: center;
  padding: 7px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
}

.bs-cv-candidate-num {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-muted);
  text-align: right;
}

.bs-cv-candidate .bs-cv-wide {
  grid-column: 2 / -1;
}

.bs-cv-icon-btn {
  height: 26px;
  border: 1px solid transparent;
  border-radius: 6px;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 14px;
  line-height: 1;
  cursor: pointer;
}

.bs-cv-icon-btn:hover:not(:disabled) {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-cv-text-btn {
  border: none;
  background: transparent;
  padding: 0;
  color: var(--info-ink);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
}

.bs-cv-text-btn:hover:not(:disabled) {
  text-decoration: underline;
}

.bs-cv-chips {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
}

.bs-cv-chip {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 2px 7px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
}

.bs-cv-empty {
  margin: auto;
  max-width: 380px;
  text-align: center;
  font-size: 12px;
  line-height: 1.5;
  color: var(--ink-muted);
}

.bs-cv-busy {
  margin: auto;
  width: min(380px, 100%);
  display: flex;
  flex-direction: column;
  gap: 9px;
  font-size: 12px;
}

.bs-cv-track {
  height: 6px;
  border-radius: 999px;
  background: var(--bg-segmented);
  overflow: hidden;
}

.bs-cv-fill {
  height: 100%;
  border-radius: 999px;
  background: var(--accent);
  transition: width 160ms ease;
}

.bs-cv-fill.is-indeterminate {
  width: 35%;
  animation: bs-cv-slide 1.3s ease-in-out infinite;
}

@keyframes bs-cv-slide {
  from { transform: translateX(-100%); }
  to { transform: translateX(290%); }
}

.bs-cv-banner {
  padding: 9px 12px;
  border-radius: 8px;
  border: 1px solid var(--bs-warn-border, color-mix(in srgb, var(--lint-warning) 42%, var(--border-subtle)));
  background: var(--lint-warning-bg);
  font-size: 12px;
  line-height: 1.4;
  overflow-wrap: anywhere;
}

.bs-cv-banner.is-ok {
  border-color: var(--bs-ok-border, color-mix(in srgb, var(--ok) 38%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 12%, var(--bg-elevated)));
}

.bs-cv-banner.is-error {
  border-color: var(--bs-err-border, color-mix(in srgb, var(--lint-error) 44%, var(--border-subtle)));
  background: var(--lint-error-bg);
  user-select: text;
}

.bs-cv-banner strong {
  font-weight: 650;
}

.bs-cv-banner span {
  display: block;
  margin-top: 2px;
  font-size: 11px;
  color: var(--ink-secondary);
}

.bs-cv-tabs {
  display: flex;
  gap: 4px;
  border-bottom: 1px solid var(--border-subtle);
}

.bs-cv-tab {
  padding: 7px 11px;
  border: none;
  border-bottom: 2px solid transparent;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 12px;
  font-weight: 600;
  cursor: pointer;
}

.bs-cv-tab[aria-selected="true"] {
  border-bottom-color: var(--accent);
  color: var(--ink-primary);
}

.bs-cv-panel {
  display: flex;
  flex-direction: column;
  gap: 10px;
}

.bs-cv-card {
  border: 1px solid var(--border-subtle);
  border-radius: 10px;
  background: var(--bg-elevated);
}

.bs-cv-card.is-open {
  border-color: var(--border-strong);
}

.bs-cv-card-head {
  display: flex;
  align-items: center;
  gap: 10px;
  padding: 10px 12px;
}

.bs-cv-card-toggle {
  flex: 1;
  min-width: 0;
  display: grid;
  grid-template-columns: auto minmax(0, 1fr) auto;
  gap: 10px;
  align-items: center;
  padding: 0;
  border: none;
  background: transparent;
  text-align: left;
  cursor: pointer;
}

.bs-cv-rank {
  font-family: var(--font-mono);
  font-size: 13px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-cv-rank.is-first {
  color: var(--accent-ink);
}

.bs-cv-name {
  display: block;
  font-size: 12.5px;
  font-weight: 650;
  overflow-wrap: anywhere;
}

.bs-cv-card-side {
  display: flex;
  flex-direction: column;
  align-items: flex-end;
  gap: 3px;
  font-size: 11px;
  color: var(--ink-secondary);
}

.bs-cv-scores {
  display: grid;
  grid-template-columns: repeat(7, minmax(0, 1fr));
  gap: 6px;
  margin: 0;
  padding: 0 12px 11px;
}

.bs-cv-scores div {
  padding: 5px 8px;
  border-radius: 7px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
}

.bs-cv-scores dt {
  font-size: 10.5px;
  color: var(--ink-muted);
}

.bs-cv-scores dd {
  margin: 0;
  font-size: 12px;
  font-weight: 600;
}

.bs-cv-scores .bs-cv-unscored {
  font-size: 11px;
  font-weight: 400;
  color: var(--ink-muted);
}

.bs-cv-scores small {
  display: block;
  font-size: 10px;
  font-weight: 400;
  color: var(--ink-muted);
}

.bs-cv-matrix {
  display: flex;
  flex-direction: column;
  gap: 12px;
  padding: 12px;
  border-top: 1px solid var(--border-subtle);
}

.bs-cv-family {
  display: flex;
  flex-direction: column;
  gap: 5px;
}

.bs-cv-list {
  list-style: none;
  margin: 0;
  padding: 0;
  display: flex;
  flex-direction: column;
  gap: 5px;
}

.bs-cv-gate {
  display: grid;
  grid-template-columns: 74px 34px minmax(0, 1fr);
  gap: 8px;
  align-items: baseline;
  padding: 5px 8px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
  font-size: 11.5px;
  line-height: 1.4;
}

.bs-cv-gate.is-fail {
  border-color: var(--bs-err-border, color-mix(in srgb, var(--lint-error) 44%, var(--border-subtle)));
}

.bs-cv-gate p {
  margin: 1px 0 0;
  font-size: 11px;
  color: var(--ink-muted);
  overflow-wrap: anywhere;
  user-select: text;
}

.bs-cv-gate.is-fail p {
  color: var(--ink-primary);
}

.bs-cv-gate-id {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-secondary);
}

.bs-cv-badge {
  display: inline-block;
  justify-self: start;
  padding: 1px 7px;
  border-radius: 999px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  font-size: 10.5px;
  font-weight: 600;
  white-space: nowrap;
  color: var(--ink-secondary);
}

.bs-cv-badge:is(.is-pass, .is-supporting) {
  border-color: var(--bs-ok-border, color-mix(in srgb, var(--ok) 38%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 12%, var(--bg-elevated)));
  color: var(--ok);
}

.bs-cv-badge:is(.is-fail, .is-contradicting) {
  border-color: var(--bs-err-border, color-mix(in srgb, var(--lint-error) 44%, var(--border-subtle)));
  background: var(--lint-error-bg);
  color: var(--lint-error);
}

.bs-cv-round {
  border-left: 2px solid var(--border-strong);
  padding: 0 0 6px 14px;
}

.bs-cv-round-head {
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  gap: 4px 10px;
  margin-bottom: 7px;
}

.bs-cv-round-head h3 {
  margin: 0;
  font-size: 12.5px;
  font-weight: 650;
}

.bs-cv-stages {
  list-style: none;
  margin: 0;
  padding: 0;
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 18px;
}

.bs-cv-stage {
  position: relative;
  display: flex;
  flex-direction: column;
  gap: 7px;
  padding: 9px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  font-size: 11.5px;
  line-height: 1.4;
}

.bs-cv-arrow {
  position: absolute;
  top: 7px;
  right: -16px;
  color: var(--ink-muted);
}

.bs-cv-stage li {
  overflow-wrap: anywhere;
  user-select: text;
}

.bs-cv-stage li + li {
  padding-top: 5px;
  border-top: 1px solid var(--border-subtle);
}

.bs-cv-stage strong {
  font-weight: 600;
}

.bs-cv-toolbar {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 7px;
}

.bs-cv-toolbar .bs-cv-spacer {
  flex: 1;
}

.bs-cv-select {
  max-width: 260px;
  padding: 5px 8px;
  border-radius: 7px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11.5px;
}

.bs-cv-citation {
  display: grid;
  grid-template-columns: 106px minmax(0, 1fr);
  gap: 4px 10px;
  align-items: baseline;
  padding: 8px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  font-size: 11.5px;
  line-height: 1.4;
}

.bs-cv-citation p {
  margin: 1px 0 0;
  color: var(--ink-secondary);
  overflow-wrap: anywhere;
  user-select: text;
}

.bs-cv-citation .bs-cv-chips {
  margin-top: 6px;
}

.bs-cv-jump {
  padding: 2px 8px;
  border-radius: 999px;
  border: 1px solid var(--bs-cv-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--info-ink);
  font-family: var(--font-mono);
  font-size: 10.5px;
  cursor: pointer;
}

.bs-cv-jump:hover {
  border-color: var(--info-ink);
}

.bs-cv-footer {
  display: flex;
  align-items: center;
  gap: 10px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
}

.bs-cv-footer-status {
  flex: 1;
  min-width: 0;
  font-size: 11.5px;
  line-height: 1.35;
  color: var(--ink-secondary);
  overflow-wrap: anywhere;
}

.bs-cv-footer-status.is-error {
  color: var(--lint-error);
}

@media (max-width: 900px) {
  .bs-cv-body {
    display: block;
    overflow-y: auto;
  }
  .bs-cv-config,
  .bs-cv-results {
    overflow: visible;
  }
  .bs-cv-config {
    border-right: none;
    border-bottom: 1px solid var(--border-subtle);
  }
  .bs-cv-scores {
    grid-template-columns: repeat(3, minmax(0, 1fr));
  }
  .bs-cv-stages {
    grid-template-columns: minmax(0, 1fr);
  }
  .bs-cv-arrow {
    top: auto;
    right: auto;
    bottom: -18px;
    left: 12px;
    transform: rotate(90deg);
  }
}

@media (max-width: 560px) {
  .bs-cv-card-head {
    flex-direction: column;
    align-items: stretch;
  }
  .bs-cv-citation {
    grid-template-columns: minmax(0, 1fr);
  }
}

@media (prefers-reduced-motion: reduce) {
  .bs-cv-fill {
    transition: none;
  }
  .bs-cv-fill.is-indeterminate {
    width: 100%;
    animation: none;
    opacity: 0.6;
  }
}
`;

/* ------------------------------------------------------------------------------------
 * Result views
 * ---------------------------------------------------------------------------------- */

const StatusBadge: React.FC<{ readonly status: GateStatus }> = ({ status }) => (
  <span className={`bs-cv-badge is-${status}`}>
    <span aria-hidden="true">{STATUS_META[status]?.icon ?? "?"} </span>
    {STATUS_META[status]?.label ?? status}
  </span>
);

/** `23/25 passed · 1 failed · 1 skipped`. Skipped gates are never folded into the passes. */
function gateCountText({ passed, failed, skipped }: GateCounts): string {
  const parts = [`${passed}/${TOTAL_GATES} gates passed`];
  if (failed > 0) parts.push(`${failed} failed`);
  if (skipped > 0) parts.push(`${skipped} skipped`);
  return parts.join(" · ");
}

const ScoreGrid: React.FC<{ readonly candidate: VerifiedCandidateScoreDto }> = ({ candidate: c }) => {
  const f3d = c.forward_3d;
  const f3dDetail = [
    isFiniteNumber(f3d?.shift_mae_ppm) ? `${f3d.shift_mae_ppm.toFixed(2)} ppm` : "",
    isFiniteNumber(f3d?.coupling_mae_hz) ? `${f3d.coupling_mae_hz.toFixed(1)} Hz` : "",
  ]
    .filter(Boolean)
    .join(", ");
  const hrmsDetail = isFiniteNumber(c.hrms?.error_ppm)
    ? `Δ${c.hrms.error_ppm >= 0 ? "+" : ""}${c.hrms.error_ppm.toFixed(2)} ppm`
    : isFiniteNumber(c.hrms?.abs_error_ppm)
      ? `|Δ| ${c.hrms.abs_error_ppm.toFixed(2)} ppm`
      : undefined;
  const cells = [
    {
      label: "HRMS",
      score: c.hrms?.score,
      detail: hrmsDetail,
    },
    {
      label: "¹H",
      score: c.proton_1d?.score,
      detail: c.proton_1d && `${c.proton_1d.matched_count}/${c.proton_1d.observed_count} matched`,
    },
    {
      label: "¹³C",
      score: c.carbon_13c?.score,
      detail: c.carbon_13c && `${c.carbon_13c.matched_count}/${c.carbon_13c.observed_count} matched`,
    },
    {
      label: "HSQC",
      score: c.hsqc?.score,
      detail: c.hsqc && `${c.hsqc.satisfied_count}/${c.hsqc.total_peaks} explained`,
    },
    {
      label: "HMBC",
      score: c.hmbc?.score,
      detail: c.hmbc && `${c.hmbc.satisfied_2_3_bond}/${c.hmbc.total_peaks} within 3 bonds`,
    },
    {
      label: "NOESY",
      score: c.noesy?.score,
      detail: c.noesy && `${c.noesy.satisfied_lt_4_5a}/${c.noesy.total_peaks} under 4.5 Å`,
    },
    { label: "3D Karplus", score: f3d?.score, detail: f3dDetail && `MAE ${f3dDetail}` },
  ];
  return (
    <dl className="bs-cv-scores">
      {cells.map((cell) => (
        <div key={cell.label}>
          <dt>{cell.label}</dt>
          {isFiniteNumber(cell.score) ? (
            <dd>
              {cell.score.toFixed(2)}
              {cell.detail ? <small>{cell.detail}</small> : null}
            </dd>
          ) : (
            <dd className="bs-cv-unscored">Not scored</dd>
          )}
        </div>
      ))}
    </dl>
  );
};

const GateMatrix: React.FC<{ readonly id: string; readonly candidate: VerifiedCandidateScoreDto }> = ({
  id,
  candidate,
}) => {
  const { outcomes } = candidate.gate_report;
  const known = new Set<string>(GATE_FAMILIES.map((f) => f.id));
  const groups = [
    ...GATE_FAMILIES.map((f) => ({
      label: f.label,
      outcomes: outcomes.filter((o) => o.family === f.id),
    })),
    { label: "Other", outcomes: outcomes.filter((o) => !known.has(o.family)) },
  ].filter((g) => g.outcomes.length > 0);
  return (
    <div id={id} className="bs-cv-matrix" role="region" aria-label={`Gate matrix for ${candidate.label}`}>
      {outcomes.length !== TOTAL_GATES && (
        <p className="bs-cv-error-text">
          The engine reported {outcomes.length} of {TOTAL_GATES} gates for this candidate.
        </p>
      )}
      {groups.map((group) => {
        const counts = countGates({ outcomes: group.outcomes });
        return (
          <div key={group.label} className="bs-cv-family">
            <div className="bs-cv-section-head">
              <h4>{group.label}</h4>
              <span className="bs-cv-note">
                {counts.passed}/{group.outcomes.length} passed
              </span>
            </div>
            <ul className="bs-cv-list">
              {group.outcomes.map((o) => (
                <li key={o.gate_id} className={`bs-cv-gate is-${o.status}`}>
                  <StatusBadge status={o.status} />
                  <span className="bs-cv-gate-id">{o.gate_id.toUpperCase()}</span>
                  <div>
                    {o.name}
                    {o.message && <p>{o.message}</p>}
                    {o.status === "fail" && o.remediation && <p>Fix: {o.remediation}</p>}
                  </div>
                </li>
              ))}
            </ul>
          </div>
        );
      })}
    </div>
  );
};

interface RankedPanelProps {
  readonly candidates: readonly VerifiedCandidateScoreDto[];
  readonly expandedIndex: number | null;
  readonly onToggle: (index: number) => void;
  readonly anyBusy: boolean;
  readonly loadingIndex: number | null;
  readonly onLoad?: (candidate: VerifiedCandidateScoreDto, index: number) => void;
}

const RankedPanel: React.FC<RankedPanelProps> = ({
  candidates,
  expandedIndex,
  onToggle,
  anyBusy,
  loadingIndex,
  onLoad,
}) => {
  const baseId = useId();
  if (candidates.length === 0) {
    return <p className="bs-cv-note">No candidates were returned, so there is nothing to rank.</p>;
  }
  return (
    <>
      {candidates.map((c, index) => {
        const open = index === expandedIndex;
        const counts = countGates(c.gate_report);
        const matrixId = `${baseId}-matrix-${index}`;
        return (
          <article key={`${index}-${c.id}`} className={`bs-cv-card ${open ? "is-open" : ""}`}>
            <div className="bs-cv-card-head">
              <button
                type="button"
                className="bs-cv-card-toggle"
                aria-expanded={open}
                aria-controls={open ? matrixId : undefined}
                onClick={() => onToggle(index)}
              >
                <span className={`bs-cv-rank ${c.rank === 1 ? "is-first" : ""}`}>#{c.rank}</span>
                <span>
                  <span className="bs-cv-name">{c.label}</span>
                  <span className="bs-cv-smiles">{c.smiles}</span>
                </span>
                <span className="bs-cv-card-side">
                  <span
                    className={`bs-cv-badge ${
                      counts.failed > 0 ? "is-fail" : counts.passed === TOTAL_GATES ? "is-pass" : ""
                    }`}
                  >
                    {gateCountText(counts)}
                  </span>
                  <span>
                    {!isFiniteNumber(c.combined_score)
                      ? "No spectral score"
                      : `${counts.failed > 0 ? "Diagnostic" : "Spectral"} score ${c.combined_score.toFixed(2)}`}
                    {c.gate_report.used_rdkit === false ? " · Rust fallback" : ""}
                    {open ? " · Hide gates" : " · Show gates"}
                  </span>
                </span>
              </button>
              {onLoad && (
                <button
                  type="button"
                  className="secondary-btn"
                  disabled={anyBusy}
                  aria-label={`Load ${c.label} onto canvas`}
                  onClick={() => onLoad(c, index)}
                >
                  {loadingIndex === index ? "Loading..." : "Load onto Canvas"}
                </button>
              )}
            </div>
            <ScoreGrid candidate={c} />
            {open && <GateMatrix id={matrixId} candidate={c} />}
          </article>
        );
      })}
    </>
  );
};

const TimelineStage: React.FC<{
  readonly title: string;
  readonly last?: boolean;
  readonly empty: string;
  readonly children: readonly React.ReactNode[];
}> = ({ title, last = false, empty, children }) => (
  <li className="bs-cv-stage">
    <h4>{title}</h4>
    {children.length > 0 ? (
      <ul className="bs-cv-list">{children}</ul>
    ) : (
      <p className="bs-cv-note">{empty}</p>
    )}
    {!last && (
      <span className="bs-cv-arrow" aria-hidden="true">
        →
      </span>
    )}
  </li>
);

const TimelinePanel: React.FC<{ readonly run: CompletedRun }> = ({ run }) => {
  const { rounds, stop_reason: stopReason } = run.report;
  if (rounds.length === 0) {
    return <p className="bs-cv-note">The engine did not record any rounds for this run.</p>;
  }
  return (
    <>
      {rounds.map((round) => {
        const labels = new Map(round.candidates.map((c) => [c.id, c.label]));
        const nameOf = (id: string): string => labels.get(id) ?? id;
        const cleared = round.candidates.filter((c) => countGates(c.gate_report).failed === 0).length;
        return (
          <section key={round.round} className="bs-cv-round" aria-label={`Round ${round.round}`}>
            <div className="bs-cv-round-head">
              <h3>Round {round.round}</h3>
              <span className="bs-cv-note">
                {cleared} of {plural(round.candidates.length, "candidate")} with no failed gates
              </span>
            </div>
            <ol className="bs-cv-stages">
              <TimelineStage title="Proposer" empty="No candidates proposed.">
                {round.candidates.map((c, i) => (
                  <li key={i}>
                    <strong>{c.label}</strong>
                    <br />
                    <span className="bs-cv-smiles">{c.smiles}</span>
                  </li>
                ))}
              </TimelineStage>
              <TimelineStage title="25-Gate Verifier" empty="Nothing to verify.">
                {round.candidates.map((c, i) => {
                  const failed = c.gate_report.outcomes.filter((o) => o.status === "fail");
                  return (
                    <li key={i}>
                      <strong>{c.label}</strong>
                      <br />
                      {gateCountText(countGates(c.gate_report))}
                      {failed.map((o) => (
                        <p key={o.gate_id} className="bs-cv-error-text">
                          ✕ {o.gate_id.toUpperCase()} {o.name}
                        </p>
                      ))}
                    </li>
                  );
                })}
              </TimelineStage>
              <TimelineStage title="Critic Defects" empty="No defects recorded.">
                {round.defects.map((d, i) => (
                  <li key={i}>
                    <strong>
                      {d.gate_id ? d.gate_id.toUpperCase() : "Spectral"} · {nameOf(d.candidate_id)}
                    </strong>
                    <br />
                    {d.summary}
                  </li>
                ))}
              </TimelineStage>
              <TimelineStage title="Repair Directives" empty="No repairs requested." last>
                {round.directives.map((d, i) => (
                  <li key={i}>
                    <strong>
                      {d.gate_id ? `${d.gate_id.toUpperCase()} · ` : ""}
                      {nameOf(d.candidate_id)}
                    </strong>
                    <br />
                    {d.instruction}
                  </li>
                ))}
              </TimelineStage>
            </ol>
          </section>
        );
      })}
      <p className="bs-cv-note">
        Stopped after {plural(rounds.length, "round")} of up to {run.request.max_rounds}.
        {stopReason ? ` ${stopReason}` : ""}
      </p>
    </>
  );
};

/** HRMS citations carry m/z in the ppm fields, so they are labelled and formatted separately. */
function citationValues(c: EvidenceCitationDto): string {
  const parts: string[] = [];
  if (c.kind === "hrms") {
    if (isFiniteNumber(c.observed_ppm)) parts.push(`Observed m/z ${c.observed_ppm.toFixed(4)}`);
    if (isFiniteNumber(c.predicted_ppm)) parts.push(`Calculated m/z ${c.predicted_ppm.toFixed(4)}`);
  } else {
    if (isFiniteNumber(c.observed_ppm)) {
      const second = isFiniteNumber(c.observed_secondary_ppm)
        ? ` / ${c.observed_secondary_ppm.toFixed(2)}`
        : "";
      parts.push(`Observed δ ${c.observed_ppm.toFixed(2)}${second} ppm`);
    }
    if (isFiniteNumber(c.predicted_ppm)) parts.push(`Predicted δ ${c.predicted_ppm.toFixed(2)} ppm`);
  }
  if (isFiniteNumber(c.bond_distance)) parts.push(plural(c.bond_distance, "bond"));
  if (isFiniteNumber(c.distance_angstrom)) parts.push(`${c.distance_angstrom.toFixed(2)} Å`);
  return parts.join(" · ");
}

interface EvidencePanelProps {
  readonly candidates: readonly VerifiedCandidateScoreDto[];
  readonly selectedIndex: number;
  readonly onSelect: (index: number) => void;
  readonly anyBusy: boolean;
  readonly copying: boolean;
  readonly exporting: boolean;
  readonly onCopyMarkdown: () => void;
  readonly onExportJson: () => void;
  readonly onFocusPpm?: CaseVerificationModalProps["onFocusPpm"];
  readonly onHighlightAtom?: CaseVerificationModalProps["onHighlightAtom"];
}

const EvidencePanel: React.FC<EvidencePanelProps> = ({
  candidates,
  selectedIndex,
  onSelect,
  anyBusy,
  copying,
  exporting,
  onCopyMarkdown,
  onExportJson,
  onFocusPpm,
  onHighlightAtom,
}) => {
  const [filter, setFilter] = useState<EvidenceSupportDto | "all">("all");
  const candidate = candidates[selectedIndex];
  const citations = candidate?.citations ?? [];
  const visible = filter === "all" ? citations : citations.filter((c) => c.support === filter);
  return (
    <>
      <div className="bs-cv-toolbar">
        <select
          className="bs-cv-select"
          aria-label="Candidate whose evidence is shown"
          value={selectedIndex}
          disabled={candidates.length === 0 || anyBusy}
          onChange={(e) => onSelect(Number(e.target.value))}
        >
          {candidates.map((c, index) => (
            <option key={`${index}-${c.id}`} value={index}>
              #{c.rank} {c.label}
            </option>
          ))}
        </select>
        <span className="bs-cv-spacer" />
        <button type="button" className="secondary-btn" disabled={anyBusy} onClick={onCopyMarkdown}>
          {copying ? "Copying..." : "Copy Markdown Audit"}
        </button>
        <button type="button" className="secondary-btn" disabled={anyBusy} onClick={onExportJson}>
          {exporting ? "Exporting..." : "Export JSON Audit"}
        </button>
      </div>
      <div className="bs-cv-toolbar" role="group" aria-label="Filter evidence">
        {(["all", ...SUPPORT_ORDER] as const).map((id) => {
          const count = id === "all" ? citations.length : citations.filter((c) => c.support === id).length;
          return (
            <button
              key={id}
              type="button"
              className={`bs-cv-choice ${filter === id ? "is-active" : ""}`}
              aria-pressed={filter === id}
              disabled={anyBusy}
              onClick={() => setFilter(id)}
            >
              {id === "all" ? "All" : SUPPORT_META[id].label} {count}
            </button>
          );
        })}
      </div>
      {visible.length === 0 ? (
        <p className="bs-cv-note">
          {citations.length === 0
            ? "No spectral evidence was cited for this candidate."
            : "No evidence of this type for this candidate."}
        </p>
      ) : (
        <ul className="bs-cv-list">
          {visible.map((c, index) => {
            const values = citationValues(c);
            const ppm = c.kind !== "hrms" && isFiniteNumber(c.observed_ppm) ? c.observed_ppm : null;
            const atomIds = onHighlightAtom ? (c.atom_ids ?? []) : [];
            const showPpm = onFocusPpm !== undefined && ppm !== null;
            return (
              <li key={index} className="bs-cv-citation">
                <span className={`bs-cv-badge is-${c.support}`}>
                  <span aria-hidden="true">{SUPPORT_META[c.support]?.icon ?? "?"} </span>
                  {SUPPORT_META[c.support]?.label ?? c.support}
                </span>
                <div>
                  <strong>{c.tag}</strong>
                  <p>{c.detail}</p>
                  {values && <p className="bs-cv-smiles">{values}</p>}
                  {(showPpm || atomIds.length > 0) && (
                    <div className="bs-cv-chips">
                      {showPpm && (
                        <button
                          type="button"
                          className="bs-cv-jump"
                          disabled={anyBusy}
                          onClick={() => onFocusPpm(ppm, c)}
                        >
                          Go to {ppm.toFixed(2)} ppm
                        </button>
                      )}
                      {candidate &&
                        atomIds.map((atomId, i) => (
                          <button
                            key={`${atomId}-${i}`}
                            type="button"
                            className="bs-cv-jump"
                            disabled={anyBusy}
                            onClick={() => onHighlightAtom?.(atomId, toProposal(candidate))}
                          >
                            Highlight {atomId}
                          </button>
                        ))}
                    </div>
                  )}
                </div>
              </li>
            );
          })}
        </ul>
      )}
    </>
  );
};

/* ------------------------------------------------------------------------------------
 * Modal
 * ---------------------------------------------------------------------------------- */

interface ParsedNumber {
  readonly value: number | null;
  readonly error: string | null;
}

function parsePositive(text: string, label: string, required: boolean): ParsedNumber {
  const trimmed = text.trim();
  if (!trimmed) return { value: null, error: required ? `Enter a ${label}.` : null };
  const value = Number(trimmed);
  return Number.isFinite(value) && value > 0
    ? { value, error: null }
    : { value: null, error: `The ${label} must be a positive number.` };
}

function seedNotice(missingSmiles: number, overflow: number): string {
  const parts: string[] = [];
  if (missingSmiles > 0) {
    parts.push(`${plural(missingSmiles, "study compound")} left out: no SMILES.`);
  }
  if (overflow > 0) {
    parts.push(`${plural(overflow, "study compound")} left out: the limit is ${MAX_CANDIDATES}.`);
  }
  return parts.join(" ");
}

function evidenceChips(observed: CaseObservedEvidenceDto): string[] {
  const chips: string[] = [];
  const add = (label: string, count: number | undefined, unit: string): void => {
    if (count) chips.push(`${label} ${plural(count, unit)}`);
  };
  if (observed.solvent?.trim()) {
    chips.push(`Solvent ${observed.solvent.trim()}`);
  }
  add("¹H", observed.observed_1h_ppm?.length, "shift");
  add("¹³C", observed.observed_13c_ppm?.length, "shift");
  add("HSQC", observed.observed_hsqc?.length, "peak");
  add("HMBC", observed.observed_hmbc?.length, "peak");
  add("NOESY", observed.observed_noesy?.length, "peak");
  if (observed.observed_carbon_multiplicities) {
    const m = observed.observed_carbon_multiplicities;
    const deptParts: string[] = [];
    if (isFiniteNumber(m.ch)) deptParts.push(`CH:${m.ch}`);
    if (isFiniteNumber(m.ch2)) deptParts.push(`CH2:${m.ch2}`);
    if (isFiniteNumber(m.ch3)) deptParts.push(`CH3:${m.ch3}`);
    if (isFiniteNumber(m.cq)) deptParts.push(`Cq:${m.cq}`);
    if (isFiniteNumber(m.ch_or_ch3)) deptParts.push(`CH/CH3:${m.ch_or_ch3}`);
    if (deptParts.length > 0) chips.push(`DEPT ${deptParts.join(" ")}`);
  }
  if (isFiniteNumber(observed.observed_1h_integral_total) && observed.observed_1h_integral_total >= 0) {
    chips.push(`¹H integral ${observed.observed_1h_integral_total.toFixed(1)} H`);
  }
  add("³J", observed.observed_3j_hz?.length, "coupling");
  if (isFiniteNumber(observed.observed_hrms_mh) && observed.observed_hrms_mh > 0) {
    chips.push(`[M+H]⁺ m/z ${observed.observed_hrms_mh.toFixed(4)}`);
  }
  return chips;
}

export const CaseVerificationModal: React.FC<CaseVerificationModalProps> = ({
  open,
  onClose,
  studyId,
  studyCompounds,
  defaultTargetFormula,
  defaultTargetExactMassDa,
  observedEvidence = NO_EVIDENCE,
  sidecarUrl,
  forward3dAvailable = true,
  onRunVerification,
  onLoadOntoCanvas,
  onFocusPpm,
  onHighlightAtom,
  onCopyMarkdown,
  onExportJson,
}) => {
  const uid = useId();
  const seedFormula = defaultTargetFormula?.trim() ?? "";
  const seedMass =
    isFiniteNumber(defaultTargetExactMassDa) && defaultTargetExactMassDa > 0
      ? defaultTargetExactMassDa.toFixed(4)
      : "";

  const [formula, setFormula] = useState("");
  const [massText, setMassText] = useState("");
  const [tolText, setTolText] = useState(DEFAULT_HRMS_TOL_PPM);
  const [maxRounds, setMaxRounds] = useState<number>(DEFAULT_MAX_ROUNDS);
  const [use3d, setUse3d] = useState(forward3dAvailable);
  const [useSidecar, setUseSidecar] = useState(false);
  const [rows, setRows] = useState<readonly CandidateRow[]>([]);
  const [rowsNotice, setRowsNotice] = useState("");

  const [busy, setBusy] = useState(false);
  const [progress, setProgress] = useState<{ pct: number; stage: string } | null>(null);
  const [runError, setRunError] = useState<string | null>(null);
  const [run, setRun] = useState<CompletedRun | null>(null);
  const [notice, setNotice] = useState<Notice | null>(null);
  const [loadingIndex, setLoadingIndex] = useState<number | null>(null);
  const [exporting, setExporting] = useState(false);
  const [copying, setCopying] = useState(false);

  const [tab, setTab] = useState<ResultTab>("ranked");
  const [expandedIndex, setExpandedIndex] = useState<number | null>(null);
  const [evidenceIndex, setEvidenceIndex] = useState(0);

  const anyBusy = busy || loadingIndex !== null || exporting || copying;

  const dialogRef = useRef<HTMLDivElement | null>(null);
  const errorRef = useRef<HTMLDivElement | null>(null);
  const outcomeRef = useRef<HTMLDivElement | null>(null);
  const addButtonRef = useRef<HTMLButtonElement | null>(null);
  const lastFocusedBeforeActionRef = useRef<HTMLElement | null>(null);
  const tabRefs = useRef(new Map<ResultTab, HTMLButtonElement>());
  const rowSeqRef = useRef(0);
  const sessionSeqRef = useRef(0);
  const runSeqRef = useRef(0);
  const anyBusyRef = useRef(false);
  const pendingFocusRef = useRef<string | null>(null);
  /** True once the user has edited the target or candidates, so reopening keeps their work. */
  const touchedRef = useRef(false);
  const wasOpenRef = useRef(false);
  const wasBusyRef = useRef(false);
  const wasAnyBusyRef = useRef(false);
  const prevStudyIdRef = useRef<string | undefined>(studyId);
  const mountedRef = useRef(true);
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    anyBusyRef.current = anyBusy;
  }, [anyBusy]);

  useEffect(() => {
    mountedRef.current = true;
    return () => {
      mountedRef.current = false;
    };
  }, []);

  const newRow = useCallback(
    (seed?: CaseVerificationSeedCompound, usedIds?: Set<string>): CandidateRow => {
      rowSeqRef.current += 1;
      const key = rowSeqRef.current;
      const preferredId = seed?.id?.trim() || `cand_manual_${key}`;
      const id = usedIds ? makeUniqueCandidateId(preferredId, usedIds) : preferredId;
      usedIds?.add(id);
      return {
        key,
        id,
        fromStudy: seed !== undefined,
        label: seed?.label ?? "",
        smiles: seed?.smiles?.trim() ?? "",
        noe_distances_3d: seed?.noe_distances_3d,
      };
    },
    [],
  );

  const seedFromStudy = useCallback(() => {
    const usable = studyCompounds.filter((c) => c.smiles?.trim());
    const kept = usable.slice(0, MAX_CANDIDATES);
    const usedIds = new Set<string>();
    setRows(kept.length > 0 ? kept.map((c) => newRow(c, usedIds)) : [newRow(undefined, usedIds)]);
    setRowsNotice(seedNotice(studyCompounds.length - usable.length, usable.length - kept.length));
    setFormula(seedFormula);
    setMassText(seedMass);
    touchedRef.current = false;
  }, [studyCompounds, seedFormula, seedMass, newRow]);

  // Auto-reset local state and cancel in-flight async work when switching studies.
  useEffect(() => {
    if (prevStudyIdRef.current === studyId) return;
    prevStudyIdRef.current = studyId;
    sessionSeqRef.current += 1;
    runSeqRef.current += 1;
    anyBusyRef.current = false;
    setBusy(false);
    setLoadingIndex(null);
    setExporting(false);
    setCopying(false);
    setProgress(null);
    setRunError(null);
    setRun(null);
    setNotice(null);
    setTab("ranked");
    setExpandedIndex(null);
    setEvidenceIndex(0);
    setTolText(DEFAULT_HRMS_TOL_PPM);
    setMaxRounds(DEFAULT_MAX_ROUNDS);
    seedFromStudy();
  }, [studyId, seedFromStudy]);

  useEffect(() => {
    if (open && !wasOpenRef.current) {
      sessionSeqRef.current += 1;
      setNotice(null);
      if (!touchedRef.current && run === null && !anyBusy) seedFromStudy();
    } else if (!open && wasOpenRef.current) {
      // External or user close invalidates any in-flight run, load, copy, or export.
      sessionSeqRef.current += 1;
      runSeqRef.current += 1;
      anyBusyRef.current = false;
      setBusy(false);
      setLoadingIndex(null);
      setExporting(false);
      setCopying(false);
      setProgress(null);
    }
    wasOpenRef.current = open;
  }, [open, run, anyBusy, seedFromStudy]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.isComposing) return;
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!anyBusyRef.current) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, onClose]);

  // Disabled controls drop focus to body, so park it on the dialog during any busy action and restore after.
  useEffect(() => {
    if (open && anyBusy && !wasAnyBusyRef.current) {
      const active = document.activeElement;
      lastFocusedBeforeActionRef.current =
        active instanceof HTMLElement && dialogRef.current?.contains(active) ? active : null;
      dialogRef.current?.focus({ preventScroll: true });
    } else if (open && !anyBusy && wasAnyBusyRef.current) {
      if (wasBusyRef.current) {
        (errorRef.current ?? outcomeRef.current ?? dialogRef.current)?.focus({ preventScroll: true });
      } else {
        const prev = lastFocusedBeforeActionRef.current;
        if (prev && prev.isConnected && !prev.hasAttribute("disabled")) {
          prev.focus({ preventScroll: true });
        } else {
          dialogRef.current?.focus({ preventScroll: true });
        }
      }
      lastFocusedBeforeActionRef.current = null;
    }
    wasAnyBusyRef.current = anyBusy;
    wasBusyRef.current = busy;
  }, [open, anyBusy, busy]);

  useEffect(() => {
    const target = pendingFocusRef.current;
    if (target === null) return;
    pendingFocusRef.current = null;
    if (target === "add") addButtonRef.current?.focus();
    else document.getElementById(target)?.focus();
  }, [rows]);

  const editRow = useCallback((key: number, patch: Partial<Pick<CandidateRow, "label" | "smiles">>) => {
    touchedRef.current = true;
    setRows((prev) => {
      const otherIds = new Set(prev.filter((r) => r.key !== key).map((r) => r.id));
      return prev.map((r) => {
        if (r.key !== key) return r;
        // An edited structure is no longer the study compound it came from.
        const detached = r.fromStudy && patch.smiles !== undefined && patch.smiles !== r.smiles;
        return {
          ...r,
          ...patch,
          ...(detached
            ? {
                id: makeUniqueCandidateId(`cand_manual_${key}`, otherIds),
                fromStudy: false,
                noe_distances_3d: undefined,
              }
            : null),
        };
      });
    });
  }, []);

  const addRow = useCallback(() => {
    touchedRef.current = true;
    setRows((prev) => {
      if (prev.length >= MAX_CANDIDATES) return prev;
      const usedIds = new Set(prev.map((r) => r.id));
      const row = newRow(undefined, usedIds);
      pendingFocusRef.current = `${uid}-name-${row.key}`;
      return [...prev, row];
    });
  }, [newRow, uid]);

  const removeRow = useCallback((key: number) => {
    touchedRef.current = true;
    pendingFocusRef.current = "add";
    setRows((prev) => prev.filter((r) => r.key !== key));
  }, []);

  const trimmedFormula = formula.trim();
  const formulaError =
    trimmedFormula && !isPlausibleFormula(trimmedFormula)
      ? "Use a valid formula such as C9H8O4, Ca(OH)2, or C9H8O4·H2O."
      : null;
  const mass = parsePositive(massText, "target mass", false);
  const tol = parsePositive(tolText, "tolerance", true);

  const sidecar = sidecarUrl?.trim() ?? "";
  const sidecarAllowed = sidecar !== "" && isLoopbackSidecarUrl(sidecar);
  const effectiveUse3d = forward3dAvailable && use3d;

  const filledRows = useMemo(
    () => rows.filter((r) => r.label.trim() !== "" || r.smiles.trim() !== ""),
    [rows],
  );
  const missingSmilesKeys = new Set(filledRows.filter((r) => !r.smiles.trim()).map((r) => r.key));

  const request = useMemo<CaseVerificationRequestDto | null>(() => {
    if (formulaError || mass.error || tol.error || tol.value === null) return null;
    if (filledRows.length === 0 || filledRows.some((r) => !r.smiles.trim())) return null;
    const usedIds = new Set<string>();
    return {
      candidates: filledRows.map((r, i) => {
        const uniqueId = makeUniqueCandidateId(r.id || `cand_manual_${i + 1}`, usedIds);
        usedIds.add(uniqueId);
        return {
          id: uniqueId,
          label: r.label.trim() || `Candidate ${i + 1}`,
          smiles: r.smiles.trim(),
          ...(r.noe_distances_3d && r.noe_distances_3d.length > 0
            ? { noe_distances_3d: r.noe_distances_3d }
            : null),
        };
      }),
      target_formula: trimmedFormula || null,
      target_exact_mass_da: mass.value,
      hrms_ppm_tol: tol.value,
      max_rounds: maxRounds,
      use_forward_nmr_3d: effectiveUse3d,
      sidecar_url: effectiveUse3d && useSidecar && sidecarAllowed ? sidecar : null,
      observed: observedEvidence,
    };
  }, [
    effectiveUse3d,
    filledRows,
    formulaError,
    mass.error,
    mass.value,
    maxRounds,
    observedEvidence,
    sidecar,
    sidecarAllowed,
    tol.error,
    tol.value,
    trimmedFormula,
    useSidecar,
  ]);

  const stale = useMemo(
    () => run !== null && JSON.stringify(request) !== JSON.stringify(run.request),
    [request, run],
  );

  const runVerification = useCallback(async () => {
    if (anyBusyRef.current || !request || !onRunVerification) return;
    anyBusyRef.current = true;
    const seq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current && seq === runSeqRef.current && sessionSeq === sessionSeqRef.current;
    setBusy(true);
    setProgress(null);
    setRunError(null);
    setNotice(null);
    try {
      const report = await onRunVerification(request, (pct, stage) => {
        if (isCurrent()) {
          setProgress({ pct: Math.max(0, Math.min(100, Math.round(pct))), stage });
        }
      });
      if (!isCurrent()) return;
      setRun({ request, report, completedAt: new Date().toISOString() });
      setTab("ranked");
      setExpandedIndex(report.ranked_candidates.length > 0 ? 0 : null);
      setEvidenceIndex(0);
    } catch (err) {
      if (isCurrent()) setRunError(errorMessage(err));
    } finally {
      if (isCurrent()) {
        anyBusyRef.current = false;
        setBusy(false);
      }
    }
  }, [request, onRunVerification]);

  const loadCandidate = useCallback(
    async (candidate: VerifiedCandidateScoreDto, index: number) => {
      if (anyBusyRef.current || !onLoadOntoCanvas) return;
      anyBusyRef.current = true;
      const sessionSeq = sessionSeqRef.current;
      const isCurrent = (): boolean => mountedRef.current && sessionSeq === sessionSeqRef.current;
      setLoadingIndex(index);
      setNotice(null);
      try {
        const res = await onLoadOntoCanvas(toProposal(candidate));
        if (!isCurrent()) return;
        setNotice(
          res === false
            ? { tone: "info", text: "Load cancelled. The canvas was not changed." }
            : { tone: "ok", text: `Loaded ${candidate.label} onto the canvas.` },
        );
      } catch (err) {
        if (isCurrent()) {
          setNotice({ tone: "error", text: `Could not load ${candidate.label}: ${errorMessage(err)}` });
        }
      } finally {
        if (isCurrent()) {
          anyBusyRef.current = false;
          setLoadingIndex(null);
        }
      }
    },
    [onLoadOntoCanvas],
  );

  const copyMarkdown = useCallback(async () => {
    if (anyBusyRef.current || !run) return;
    anyBusyRef.current = true;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean => mountedRef.current && sessionSeq === sessionSeqRef.current;
    setCopying(true);
    setNotice(null);
    try {
      const rawMarkdown = typeof run.report.markdown_summary === "string" ? run.report.markdown_summary : "";
      const markdown = rawMarkdown.trim();
      if (!markdown) {
        if (isCurrent()) {
          setNotice({ tone: "error", text: "The engine returned no Markdown audit. Use Export JSON Audit." });
        }
        return;
      }
      if (onCopyMarkdown) {
        await onCopyMarkdown(markdown);
      } else if (navigator.clipboard?.writeText) {
        await navigator.clipboard.writeText(markdown);
      } else {
        throw new Error("Clipboard API is unavailable in this environment.");
      }
      if (isCurrent()) setNotice({ tone: "ok", text: "Markdown audit copied." });
    } catch (err) {
      if (isCurrent()) {
        setNotice({ tone: "error", text: `Could not copy the audit: ${errorMessage(err)}` });
      }
    } finally {
      if (isCurrent()) {
        anyBusyRef.current = false;
        setCopying(false);
      }
    }
  }, [run, onCopyMarkdown]);

  const exportJson = useCallback(async () => {
    if (anyBusyRef.current || !run) return;
    anyBusyRef.current = true;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean => mountedRef.current && sessionSeq === sessionSeqRef.current;
    const filename = auditFilename(run);
    setExporting(true);
    setNotice(null);
    try {
      const json = JSON.stringify(
        {
          schema: "bondsmith.case_verification_audit.v1",
          completed_at: run.completedAt,
          request: run.request,
          report: run.report,
        },
        null,
        2,
      );
      if (!onExportJson) {
        downloadJson(filename, json);
        // The browser does not report whether the file was written, so do not claim it was saved.
        if (isCurrent()) setNotice({ tone: "info", text: `Download started: ${filename}` });
        return;
      }
      const res = await onExportJson(filename, json);
      if (!isCurrent()) return;
      setNotice(
        res === false
          ? { tone: "info", text: "Export cancelled. No file was saved." }
          : { tone: "ok", text: `Exported ${filename}` },
      );
    } catch (err) {
      if (isCurrent()) {
        setNotice({ tone: "error", text: `Could not export the audit: ${errorMessage(err)}` });
      }
    } finally {
      if (isCurrent()) {
        anyBusyRef.current = false;
        setExporting(false);
      }
    }
  }, [run, onExportJson]);

  const onTabKeyDown = (e: React.KeyboardEvent): void => {
    if (anyBusyRef.current) return;
    const current = RESULT_TABS.findIndex((t) => t.id === tab);
    const last = RESULT_TABS.length - 1;
    let next: number;
    if (e.key === "ArrowRight") next = current === last ? 0 : current + 1;
    else if (e.key === "ArrowLeft") next = current === 0 ? last : current - 1;
    else if (e.key === "Home") next = 0;
    else if (e.key === "End") next = last;
    else return;
    e.preventDefault();
    const target = RESULT_TABS[next];
    if (!target) return;
    setTab(target.id);
    tabRefs.current.get(target.id)?.focus();
  };

  if (!open) return null;

  const requestClose = (): void => {
    if (!anyBusyRef.current) onClose();
  };
  const chips = evidenceChips(observedEvidence);
  const outcome = run ? describeOutcome(run.report) : null;
  const usedFallbackOnly =
    run !== null &&
    run.report.ranked_candidates.length > 0 &&
    run.report.ranked_candidates.every((c) => c.gate_report.used_rdkit === false);
  const autoFilled = (seedFormula !== "" && formula === seedFormula) || (seedMass !== "" && massText === seedMass);
  const blockedReason = !onRunVerification
    ? "The verification engine is not connected in this build."
    : filledRows.length === 0
      ? "Add at least one candidate SMILES to run."
      : request === null
        ? "Fix the highlighted fields to run."
        : null;

  return (
    <div
      className="palette-backdrop bs-cv-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget) requestClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-cv-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={`${uid}-title`}
        aria-busy={anyBusy}
        tabIndex={-1}
      >
        <header className="bs-cv-head">
          <div>
            <h2 id={`${uid}-title`}>Structure Verification</h2>
            <p>Check candidate isomers against 25 chemistry gates, repair the failures, and audit the evidence.</p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={anyBusy}
            onClick={requestClose}
            aria-label="Close structure verification"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-cv-body">
          <div className="bs-cv-config">
            <section className="bs-cv-section" aria-labelledby={`${uid}-target`}>
              <h3 id={`${uid}-target`}>Target</h3>
              <div className="bs-cv-field">
                <label htmlFor={`${uid}-formula`}>Molecular formula</label>
                <input
                  id={`${uid}-formula`}
                  type="text"
                  className="bs-cv-input"
                  value={formula}
                  disabled={anyBusy}
                  spellCheck={false}
                  autoComplete="off"
                  placeholder="C9H8O4"
                  aria-invalid={formulaError !== null}
                  aria-describedby={formulaError ? `${uid}-formula-error` : undefined}
                  onChange={(e) => {
                    touchedRef.current = true;
                    setFormula(e.target.value);
                  }}
                />
                {formulaError && (
                  <p id={`${uid}-formula-error`} className="bs-cv-error-text">
                    {formulaError}
                  </p>
                )}
              </div>
              <div className="bs-cv-field-row">
                <div className="bs-cv-field">
                  <label htmlFor={`${uid}-mass`}>Neutral exact mass (Da)</label>
                  <input
                    id={`${uid}-mass`}
                    type="text"
                    inputMode="decimal"
                    className="bs-cv-input"
                    value={massText}
                    disabled={anyBusy}
                    autoComplete="off"
                    placeholder="180.0423"
                    aria-invalid={mass.error !== null}
                    aria-describedby={mass.error ? `${uid}-mass-error` : undefined}
                    onChange={(e) => {
                      touchedRef.current = true;
                      setMassText(e.target.value);
                    }}
                  />
                </div>
                <div className="bs-cv-field">
                  <label htmlFor={`${uid}-tol`}>Tolerance (ppm)</label>
                  <input
                    id={`${uid}-tol`}
                    type="text"
                    inputMode="decimal"
                    className="bs-cv-input"
                    value={tolText}
                    disabled={anyBusy}
                    autoComplete="off"
                    aria-invalid={tol.error !== null}
                    aria-describedby={tol.error ? `${uid}-tol-error` : undefined}
                    onChange={(e) => {
                      setTolText(e.target.value);
                    }}
                  />
                </div>
              </div>
              {mass.error && (
                <p id={`${uid}-mass-error`} className="bs-cv-error-text">
                  {mass.error}
                </p>
              )}
              {tol.error && (
                <p id={`${uid}-tol-error`} className="bs-cv-error-text">
                  {tol.error}
                </p>
              )}
              {autoFilled && (
                <p className="bs-cv-note">
                  Filled in from the active structure. Enter your measured HRMS values for an independent check.
                </p>
              )}
            </section>

            <section className="bs-cv-section" aria-labelledby={`${uid}-candidates`}>
              <div className="bs-cv-section-head">
                <h3 id={`${uid}-candidates`}>
                  Candidates ({rows.length}/{MAX_CANDIDATES})
                </h3>
                <button type="button" className="bs-cv-text-btn" disabled={anyBusy} onClick={seedFromStudy}>
                  Reload from study
                </button>
              </div>
              {rowsNotice && <p className="bs-cv-note">{rowsNotice}</p>}
              {rows.map((row, index) => {
                const missing = missingSmilesKeys.has(row.key);
                return (
                  <div key={row.key} className="bs-cv-candidate" role="group" aria-label={`Candidate ${index + 1}`}>
                    <span className="bs-cv-candidate-num">{index + 1}</span>
                    <input
                      id={`${uid}-name-${row.key}`}
                      type="text"
                      className="bs-cv-input"
                      value={row.label}
                      disabled={anyBusy}
                      autoComplete="off"
                      placeholder="Name"
                      aria-label={`Name of candidate ${index + 1}`}
                      onChange={(e) => editRow(row.key, { label: e.target.value })}
                    />
                    <button
                      type="button"
                      className="bs-cv-icon-btn"
                      disabled={anyBusy}
                      aria-label={`Remove candidate ${index + 1}`}
                      title="Remove candidate"
                      onClick={() => removeRow(row.key)}
                    >
                      ×
                    </button>
                    <input
                      type="text"
                      className="bs-cv-input is-mono bs-cv-wide"
                      value={row.smiles}
                      disabled={anyBusy}
                      spellCheck={false}
                      autoComplete="off"
                      autoCapitalize="off"
                      placeholder="SMILES"
                      aria-label={`SMILES of candidate ${index + 1}`}
                      aria-invalid={missing}
                      aria-describedby={missing ? `${uid}-smiles-error-${row.key}` : undefined}
                      onChange={(e) => editRow(row.key, { smiles: e.target.value })}
                    />
                    {missing && (
                      <p id={`${uid}-smiles-error-${row.key}`} className="bs-cv-error-text bs-cv-wide">
                        Enter a SMILES or remove this row.
                      </p>
                    )}
                  </div>
                );
              })}
              <button
                ref={addButtonRef}
                type="button"
                className="secondary-btn"
                disabled={anyBusy || rows.length >= MAX_CANDIDATES}
                onClick={addRow}
              >
                Add candidate
              </button>
            </section>

            <section className="bs-cv-section" aria-labelledby={`${uid}-evidence`}>
              <h3 id={`${uid}-evidence`}>Spectral evidence</h3>
              {chips.length > 0 ? (
                <div className="bs-cv-chips">
                  {chips.map((chip) => (
                    <span key={chip} className="bs-cv-chip">
                      {chip}
                    </span>
                  ))}
                </div>
              ) : (
                <p className="bs-cv-note">
                  No peaks are linked, so candidates cannot be scored against spectra.
                </p>
              )}
              <label className="bs-cv-toggle">
                <input
                  type="checkbox"
                  checked={effectiveUse3d}
                  disabled={anyBusy || !forward3dAvailable}
                  onChange={(e) => {
                    setUse3d(e.target.checked);
                  }}
                />
                <span className="bs-cv-toggle-text">
                  3D forward NMR scoring
                  <span className="bs-cv-note">
                    {forward3dAvailable
                      ? "Ring-current shifts and Karplus ³J couplings from conformers"
                      : "3D forward NMR scoring is unavailable in this backend build."}
                  </span>
                </span>
              </label>
              {!forward3dAvailable ? null : sidecar === "" ? (
                <p className="bs-cv-note">No local 3D ML sidecar is configured. The built-in physics model is used.</p>
              ) : sidecarAllowed ? (
                <label className="bs-cv-toggle">
                  <input
                    type="checkbox"
                    checked={effectiveUse3d && useSidecar}
                    disabled={anyBusy || !effectiveUse3d}
                    onChange={(e) => {
                      setUseSidecar(e.target.checked);
                    }}
                  />
                  <span className="bs-cv-toggle-text">
                    Local 3D ML sidecar
                    <span className="bs-cv-url">{sidecar}</span>
                  </span>
                </label>
              ) : (
                <p className="bs-cv-error-text">
                  The configured sidecar is not a valid loopback URL, so it will not be used:{" "}
                  <span className="bs-cv-url">{sidecar}</span>
                </p>
              )}
            </section>

            <section className="bs-cv-section">
              <h3 id={`${uid}-rounds`}>Maximum repair rounds</h3>
              <div className="bs-cv-segments" role="group" aria-labelledby={`${uid}-rounds`}>
                {ROUND_CHOICES.map((n) => (
                  <button
                    key={n}
                    type="button"
                    className={`bs-cv-choice ${maxRounds === n ? "is-active" : ""}`}
                    aria-pressed={maxRounds === n}
                    disabled={anyBusy}
                    onClick={() => {
                      setMaxRounds(n);
                    }}
                  >
                    {n}
                  </button>
                ))}
              </div>
            </section>
          </div>

          <div className="bs-cv-results">
            {busy ? (
              <div className="bs-cv-busy" role="status" aria-live="polite">
                <span>
                  {progress?.stage ||
                    `Checking ${plural(filledRows.length, "candidate")} against ${TOTAL_GATES} gates, up to ${plural(maxRounds, "round")}...`}
                </span>
                <div className="bs-cv-track" aria-hidden="true">
                  <div
                    className={`bs-cv-fill ${progress ? "" : "is-indeterminate"}`}
                    style={progress ? { width: `${progress.pct}%` } : undefined}
                  />
                </div>
              </div>
            ) : (
              <>
                {runError !== null && (
                  <div ref={errorRef} className="bs-cv-banner is-error" role="alert" tabIndex={-1}>
                    <strong>Verification failed.</strong> {runError}
                    {run && <span>The results below are from the previous run.</span>}
                  </div>
                )}
                {!run && runError === null && (
                  <p className="bs-cv-empty">
                    Run the verification to rank your candidates, see which gates each one fails, and trace every
                    score back to a peak.
                  </p>
                )}
                {run && outcome && (
                  <>
                    <div
                      ref={outcomeRef}
                      className={`bs-cv-banner ${outcome.ok ? "is-ok" : ""}`}
                      role="status"
                      tabIndex={-1}
                    >
                      <strong>{outcome.text}</strong>
                      {usedFallbackOnly && (
                        <span>RDKit was unavailable; gates were evaluated using the pure-Rust chemistry fallback.</span>
                      )}
                      {stale && runError === null && (
                        <span>The inputs have changed since this run. Run again to update the results.</span>
                      )}
                    </div>
                    <div className="bs-cv-tabs" role="tablist" aria-label="Verification results">
                      {RESULT_TABS.map((t) => (
                        <button
                          key={t.id}
                          ref={(el) => {
                            if (el) tabRefs.current.set(t.id, el);
                            else tabRefs.current.delete(t.id);
                          }}
                          id={`${uid}-tab-${t.id}`}
                          type="button"
                          role="tab"
                          className="bs-cv-tab"
                          aria-selected={tab === t.id}
                          aria-controls={`${uid}-panel`}
                          tabIndex={tab === t.id ? 0 : -1}
                          disabled={anyBusy}
                          onClick={() => setTab(t.id)}
                          onKeyDown={onTabKeyDown}
                        >
                          {t.label}
                        </button>
                      ))}
                    </div>
                    <div
                      id={`${uid}-panel`}
                      className="bs-cv-panel"
                      role="tabpanel"
                      aria-labelledby={`${uid}-tab-${tab}`}
                      tabIndex={0}
                    >
                      {tab === "ranked" && (
                        <RankedPanel
                          candidates={run.report.ranked_candidates}
                          expandedIndex={expandedIndex}
                          onToggle={(i) => setExpandedIndex((prev) => (prev === i ? null : i))}
                          anyBusy={anyBusy}
                          loadingIndex={loadingIndex}
                          onLoad={onLoadOntoCanvas ? (c, i) => void loadCandidate(c, i) : undefined}
                        />
                      )}
                      {tab === "timeline" && <TimelinePanel run={run} />}
                      {tab === "evidence" && (
                        <EvidencePanel
                          candidates={run.report.ranked_candidates}
                          selectedIndex={evidenceIndex}
                          onSelect={setEvidenceIndex}
                          anyBusy={anyBusy}
                          copying={copying}
                          exporting={exporting}
                          onCopyMarkdown={() => void copyMarkdown()}
                          onExportJson={() => void exportJson()}
                          onFocusPpm={onFocusPpm}
                          onHighlightAtom={onHighlightAtom}
                        />
                      )}
                    </div>
                  </>
                )}
              </>
            )}
          </div>
        </div>

        <footer className="bs-cv-footer">
          <button type="button" className="secondary-btn" disabled={anyBusy} onClick={requestClose}>
            Close
          </button>
          <span
            className={`bs-cv-footer-status ${notice?.tone === "error" ? "is-error" : ""}`}
            role="status"
            aria-live="polite"
          >
            {notice?.text ?? (anyBusy ? "" : blockedReason)}
          </span>
          <button
            type="button"
            className="primary-btn"
            disabled={anyBusy || request === null || !onRunVerification}
            onClick={() => void runVerification()}
          >
            {busy ? "Verifying..." : "Run 25-Gate Verification"}
          </button>
        </footer>
      </div>
    </div>
  );
};

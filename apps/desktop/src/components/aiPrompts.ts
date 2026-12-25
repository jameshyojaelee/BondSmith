import type { StructureWarningDto } from "../ipc/client";

export interface StructureReviewContext {
  readonly label: string;
  readonly smiles: string;
  readonly formula: string;
  readonly cipLabels: readonly string[];
  readonly warnings: readonly StructureWarningDto[];
}

export function buildStructureReviewPrompt(
  ctx: StructureReviewContext,
  focusWarning?: StructureWarningDto,
): string {
  const headerLines = [
    `Review the active BondSmith structure "${ctx.label || "Active Compound"}":`,
    `- Formula: ${ctx.formula || "(empty)"}`,
    `- SMILES: ${ctx.smiles || "(not yet computed)"}`,
    ...(ctx.cipLabels.length > 0 ? [`- CIP Stereocenters: ${ctx.cipLabels.join(", ")}`] : []),
  ];

  const formatWarning = (w: StructureWarningDto): string =>
    `  • [${w.severity.toUpperCase()} · ${w.code} · ${w.category}] ${w.title}: ${w.message}` +
    (w.atom_ids.length > 0 ? ` (atoms: ${w.atom_ids.join(", ")})` : "") +
    (w.bond_ids.length > 0 ? ` (bonds: ${w.bond_ids.join(", ")})` : "") +
    (w.fix_hint ? ` [suggested fix: ${w.fix_hint}]` : "");

  if (focusWarning) {
    return [
      ...headerLines,
      "",
      "Structure Check flagged this specific issue:",
      formatWarning(focusWarning),
      "",
      "Please explain the chemical issue clearly and recommend (or apply via BondSmith tools) a verified correction.",
    ].join("\n");
  }

  if (ctx.warnings.length > 0) {
    return [
      ...headerLines,
      "",
      `Structure Check reported ${ctx.warnings.length} diagnostic${ctx.warnings.length === 1 ? "" : "s"}:`,
      ...ctx.warnings.map(formatWarning),
      "",
      "Please review each warning, explain the underlying chemistry (valence, stereochemistry, or 2D geometry), and recommend or apply verified fixes.",
    ].join("\n");
  }

  return [
    ...headerLines,
    "",
    "Live Structure Check found 0 valence or stereochemistry warnings. Please perform a deeper scientific sanity check using validate_structure / analyze_molecule: check tautomerism, stereochemical assignments, formal charges, synthetic feasibility, and publication clarity.",
  ].join("\n");
}

import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";

export type QuickInsertTab = "search" | "templates";

export type QuickInsertMode = "insert" | "replace";

export type QuickInsertCategory =
  | "Drug"
  | "Amino Acid"
  | "Reagent"
  | "Solvent"
  | "IUPAC"
  | (string & {});

export interface QuickInsertHit {
  readonly id?: string;
  readonly name: string;
  readonly smiles: string;
  readonly cas?: string | null;
  readonly category: QuickInsertCategory;
  readonly formula?: string | null;
  readonly mw?: number | null;
  readonly aliases?: readonly string[];
}

export type TemplateCategory =
  | "All"
  | "Protecting Groups"
  | "Ligands"
  | "Bicyclics & Rings"
  | "Amino Acids"
  | "Nucleobases"
  | "Sugars"
  | "Heterocycles";

export interface ChemTemplateDto {
  readonly id: string;
  readonly abbr: string;
  readonly name: string;
  readonly category: string;
  readonly smiles: string;
  readonly formula?: string | null;
  readonly description?: string | null;
}

export interface QuickInsertSelection {
  readonly kind: "hit" | "direct" | "template";
  readonly query: string;
  readonly label: string;
  readonly smiles?: string;
  readonly cas?: string | null;
  readonly templateId?: string;
  readonly mode: QuickInsertMode;
}

export interface QuickInsertModalProps {
  readonly open: boolean;
  readonly initialTab?: QuickInsertTab;
  readonly activeTab?: "name" | "templates";
  readonly onActiveTabChange?: (tab: "name" | "templates") => void;
  readonly initialQuery?: string;
  readonly results: readonly QuickInsertHit[];
  readonly templates?: readonly ChemTemplateDto[];
  readonly loading?: boolean;
  readonly error?: string | null;
  readonly searchDebounceMs?: number;
  readonly onClose: () => void;
  readonly onSearch: (query: string) => void;
  readonly onInsert: (selection: QuickInsertSelection) => void | Promise<void>;
  readonly onSelectTemplate?: (
    template: ChemTemplateDto,
    mode: QuickInsertMode,
  ) => void | Promise<void>;
}

export const TEMPLATE_CATEGORIES: readonly TemplateCategory[] = [
  "All",
  "Protecting Groups",
  "Ligands",
  "Bicyclics & Rings",
  "Amino Acids",
  "Nucleobases",
  "Sugars",
  "Heterocycles",
];

/**
 * Curated offline fallback template catalog used when `templates` prop is not supplied yet.
 * Passing `templates` from the desktop IPC bridge overrides this list seamlessly.
 */
export const DEFAULT_CHEM_TEMPLATES: readonly ChemTemplateDto[] = [
  // Protecting Groups
  {
    id: "pg-boc",
    abbr: "Boc",
    name: "tert-Butoxycarbonyl",
    category: "Protecting Groups",
    smiles: "CC(C)(C)OC(=O)O",
    formula: "C5H9O2",
    description: "Acid-labile amine protecting group",
  },
  {
    id: "pg-fmoc",
    abbr: "Fmoc",
    name: "9-Fluorenylmethyloxycarbonyl",
    category: "Protecting Groups",
    smiles: "O=C(OCC1c2ccccc2-c2ccccc12)O",
    formula: "C15H11O2",
    description: "Base-labile peptide protecting group",
  },
  {
    id: "pg-cbz",
    abbr: "Cbz",
    name: "Benzyloxycarbonyl",
    category: "Protecting Groups",
    smiles: "O=C(OCc1ccccc1)O",
    formula: "C8H7O2",
    description: "Hydrogenolysis-labile carbamate",
  },
  {
    id: "pg-tbs",
    abbr: "TBS",
    name: "tert-Butyldimethylsilyl",
    category: "Protecting Groups",
    smiles: "CC(C)(C)[Si](C)(C)O",
    formula: "C6H15Si",
    description: "Fluoride-labile alcohol silyl ether",
  },
  {
    id: "pg-ts",
    abbr: "Ts",
    name: "p-Toluenesulfonyl (Tosyl)",
    category: "Protecting Groups",
    smiles: "Cc1ccc(S(=O)(=O)O)cc1",
    formula: "C7H7O2S",
    description: "Sulfonate leaving / protecting group",
  },
  {
    id: "pg-pmbz",
    abbr: "PMB",
    name: "4-Methoxybenzyl",
    category: "Protecting Groups",
    smiles: "COc1ccc(CO)cc1",
    formula: "C8H9O",
    description: "DDQ-cleavable benzyl ether",
  },
  // Ligands
  {
    id: "lig-binap",
    abbr: "BINAP",
    name: "2,2'-Bis(diphenylphosphino)-1,1'-binaphthyl",
    category: "Ligands",
    smiles: "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1",
    formula: "C44H32P2",
    description: "Axially chiral atropisomeric diphosphine",
  },
  {
    id: "lig-xphos",
    abbr: "XPhos",
    name: "2-Dicyclohexylphosphino-2',4',6'-triisopropylbiphenyl",
    category: "Ligands",
    smiles: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
    formula: "C33H49P",
    description: "Buchwald dialkylbiaryl cross-coupling ligand",
  },
  {
    id: "lig-pph3",
    abbr: "PPh3",
    name: "Triphenylphosphine",
    category: "Ligands",
    smiles: "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    formula: "C18H15P",
    description: "Classic triarylphosphine ligand",
  },
  {
    id: "lig-dppp",
    abbr: "dppp",
    name: "1,3-Bis(diphenylphosphino)propane",
    category: "Ligands",
    smiles: "c1ccc(P(CCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
    formula: "C27H26P2",
    description: "Bidentate propane-bridged diphosphine",
  },
  // Bicyclics & Rings
  {
    id: "ring-adamantane",
    abbr: "Adamantane",
    name: "Tricyclo[3.3.1.1(3,7)]decane",
    category: "Bicyclics & Rings",
    smiles: "C1C2CC3CC1CC(C2)C3",
    formula: "C10H16",
    description: "Diamondoid cage hydrocarbon",
  },
  {
    id: "ring-norbornane",
    abbr: "Norbornane",
    name: "Bicyclo[2.2.1]heptane",
    category: "Bicyclics & Rings",
    smiles: "C1CC2CCC1C2",
    formula: "C7H12",
    description: "Bridged bicyclic scaffold",
  },
  {
    id: "ring-decalin",
    abbr: "Decalin",
    name: "Decahydronaphthalene",
    category: "Bicyclics & Rings",
    smiles: "C1CCC2CCCCC2C1",
    formula: "C10H18",
    description: "Fused 6,6-bicyclic hydrocarbon",
  },
  {
    id: "ring-bcp",
    abbr: "BCP",
    name: "Bicyclo[1.1.1]pentane",
    category: "Bicyclics & Rings",
    smiles: "C1C2CC1C2",
    formula: "C5H8",
    description: "Para-phenylene 3D bioisostere",
  },
  // Amino Acids
  {
    id: "aa-ala",
    abbr: "L-Ala",
    name: "L-Alanine",
    category: "Amino Acids",
    smiles: "C[C@H](N)C(=O)O",
    formula: "C3H7NO2",
    description: "Aliphatic proteinogenic amino acid",
  },
  {
    id: "aa-pro",
    abbr: "L-Pro",
    name: "L-Proline",
    category: "Amino Acids",
    smiles: "O=C(O)[C@@H]1CCCN1",
    formula: "C5H9NO2",
    description: "Cyclic secondary amine amino acid",
  },
  {
    id: "aa-trp",
    abbr: "L-Trp",
    name: "L-Tryptophan",
    category: "Amino Acids",
    smiles: "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
    formula: "C11H12N2O2",
    description: "Indole-bearing aromatic amino acid",
  },
  // Nucleobases
  {
    id: "nuc-ade",
    abbr: "Adenine",
    name: "6-Aminopurine",
    category: "Nucleobases",
    smiles: "Nc1ncnc2[nH]cnc12",
    formula: "C5H5N5",
    description: "Purine nucleobase (A)",
  },
  {
    id: "nuc-gua",
    abbr: "Guanine",
    name: "2-Amino-6-hydroxypurine",
    category: "Nucleobases",
    smiles: "Nc1nc2[nH]cnc2c(=O)[nH]1",
    formula: "C5H5N5O",
    description: "Purine nucleobase (G)",
  },
  {
    id: "nuc-cyt",
    abbr: "Cytosine",
    name: "4-Aminopyrimidin-2(1H)-one",
    category: "Nucleobases",
    smiles: "Nc1cc[nH]c(=O)n1",
    formula: "C4H5N3O",
    description: "Pyrimidine nucleobase (C)",
  },
  // Sugars
  {
    id: "sug-glc",
    abbr: "D-Glc",
    name: "β-D-Glucopyranose",
    category: "Sugars",
    smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    formula: "C6H12O6",
    description: "Hexose pyranose monosaccharide",
  },
  {
    id: "sug-rib",
    abbr: "D-Rib",
    name: "β-D-Ribofuranose",
    category: "Sugars",
    smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O",
    formula: "C5H10O5",
    description: "RNA pentose furanose sugar",
  },
  // Heterocycles
  {
    id: "het-indole",
    abbr: "Indole",
    name: "1H-Indole",
    category: "Heterocycles",
    smiles: "c1ccc2[nH]ccc2c1",
    formula: "C8H7N",
    description: "Benzo-fused pyrrole scaffold",
  },
  {
    id: "het-pyridine",
    abbr: "Pyridine",
    name: "Pyridine",
    category: "Heterocycles",
    smiles: "c1ccncc1",
    formula: "C5H5N",
    description: "6-membered nitrogen heteroaromatic",
  },
  {
    id: "het-quinoline",
    abbr: "Quinoline",
    name: "Quinoline",
    category: "Heterocycles",
    smiles: "c1ccc2ncccc2c1",
    formula: "C9H7N",
    description: "Benzo-fused pyridine heterocycle",
  },
  {
    id: "het-imidazole",
    abbr: "Imidazole",
    name: "1H-Imidazole",
    category: "Heterocycles",
    smiles: "c1c[nH]cn1",
    formula: "C3H4N2",
    description: "Amphoteric 1,3-diazole ring",
  },
];

const QUICK_EXAMPLES: readonly string[] = [
  "aspirin",
  "4-bromoanisole",
  "50-78-2",
  "c1ccc(cc1)B(O)O",
];

type SearchRowItem =
  | { readonly kind: "hit"; readonly key: string; readonly hit: QuickInsertHit }
  | { readonly kind: "direct"; readonly key: string; readonly rawQuery: string };

/** Render molecular formulas like C9H8O4 with typographic subscripts. */
function renderFormula(formula: string): React.ReactNode {
  const parts = formula.split(/(\d+)/g);
  return parts.map((part, idx) =>
    /^\d+$/.test(part) ? (
      <sub key={idx} style={{ fontSize: "0.78em", lineHeight: 0 }}>
        {part}
      </sub>
    ) : (
      <React.Fragment key={idx}>{part}</React.Fragment>
    ),
  );
}

function getCategoryPillTone(category: string): {
  readonly bg: string;
  readonly color: string;
  readonly border: string;
} {
  const normalized = category.trim().toLowerCase();
  if (normalized === "drug") {
    return {
      bg: "var(--accent-tint)",
      color: "var(--accent-ink)",
      border: "rgba(var(--accent-rgb), 0.24)",
    };
  }
  if (normalized === "amino acid" || normalized === "amino acids") {
    return {
      bg: "var(--lint-info-bg)",
      color: "var(--info-ink)",
      border: "var(--selection-soft)",
    };
  }
  if (normalized === "reagent") {
    return {
      bg: "var(--lint-warning-bg)",
      color: "var(--lint-warning)",
      border: "rgba(180, 83, 9, 0.24)",
    };
  }
  if (normalized === "solvent") {
    return {
      bg: "rgba(21, 115, 71, 0.12)",
      color: "var(--ok)",
      border: "rgba(21, 115, 71, 0.24)",
    };
  }
  return {
    bg: "var(--bg-hover)",
    color: "var(--ink-secondary)",
    border: "var(--border-subtle)",
  };
}

const SCOPED_STYLES = `
.bs-qi-backdrop {
  position: fixed;
  inset: 0;
  z-index: 55;
  background: var(--backdrop);
  backdrop-filter: blur(4px);
  -webkit-backdrop-filter: blur(4px);
  display: flex;
  align-items: flex-start;
  justify-content: center;
  padding: 68px 16px 24px;
  overflow-y: auto;
}

.bs-qi-dialog {
  width: min(680px, 100%);
  max-width: 680px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 14px;
  box-shadow:
    0 24px 60px rgba(var(--shadow-rgb), 0.24),
    0 2px 8px rgba(var(--shadow-rgb), 0.08);
  overflow: hidden;
  display: flex;
  flex-direction: column;
  color: var(--ink-primary);
  font-family: var(--font-ui);
}

.bs-qi-header {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 10px 14px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-qi-tabs {
  display: inline-flex;
  align-items: center;
  gap: 2px;
  padding: 2px;
  border-radius: 8px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
}

.bs-qi-tab {
  border: none;
  background: transparent;
  color: var(--ink-secondary);
  padding: 5px 11px;
  border-radius: 6px;
  font-size: 12px;
  font-weight: 500;
  line-height: 1.1;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 6px;
  transition: background 110ms ease, color 110ms ease, box-shadow 110ms ease;
}

.bs-qi-tab:hover {
  color: var(--ink-primary);
}

.bs-qi-tab.is-active {
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-weight: 600;
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.1);
}

.bs-qi-tab-count {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 1px 5px;
  border-radius: 999px;
  background: var(--bg-hover);
  color: var(--ink-muted);
}

.bs-qi-tab.is-active .bs-qi-tab-count {
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-qi-tab-kbd {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 500;
  padding: 1px 4px;
  border-radius: 4px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-muted);
  line-height: 1.1;
  opacity: 0.85;
}

.bs-qi-tab.is-active .bs-qi-tab-kbd {
  background: var(--bg-segmented);
  border-color: var(--border-strong);
  color: var(--ink-secondary);
}

.bs-qi-header-right {
  display: inline-flex;
  align-items: center;
  gap: 8px;
}

.bs-qi-close {
  width: 26px;
  height: 26px;
  border: 1px solid transparent;
  border-radius: 6px;
  background: transparent;
  color: var(--ink-muted);
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  font-size: 16px;
  line-height: 1;
  transition: background 100ms ease, color 100ms ease;
}

.bs-qi-close:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-qi-search-wrap {
  display: flex;
  align-items: center;
  gap: 10px;
  padding: 12px 16px;
  border-bottom: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
}

.bs-qi-search-icon {
  color: var(--ink-muted);
  flex-shrink: 0;
  display: inline-flex;
}

.bs-qi-input {
  flex: 1;
  min-width: 0;
  border: none;
  outline: none;
  background: transparent;
  color: var(--ink-primary);
  font-family: var(--font-ui);
  font-size: 13.5px;
  line-height: 1.4;
  user-select: text;
}

.bs-qi-input::placeholder {
  color: var(--ink-muted);
}

.bs-qi-clear-btn {
  border: none;
  background: var(--bg-hover);
  color: var(--ink-secondary);
  width: 20px;
  height: 20px;
  border-radius: 999px;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  font-size: 12px;
  flex-shrink: 0;
}

.bs-qi-clear-btn:hover {
  background: var(--border-strong);
  color: var(--ink-primary);
}

.bs-qi-status-pill {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 2px 7px;
  border-radius: 999px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
  color: var(--ink-muted);
  flex-shrink: 0;
}

.bs-qi-error {
  margin: 10px 14px 0;
  padding: 8px 11px;
  border-radius: 8px;
  background: var(--lint-error-bg);
  color: var(--lint-error);
  font-size: 12px;
  line-height: 1.4;
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-qi-list {
  max-height: 356px;
  overflow-y: auto;
  padding: 8px;
  display: flex;
  flex-direction: column;
  gap: 3px;
}

.bs-qi-row {
  width: 100%;
  border: 1px solid transparent;
  border-left: 3px solid transparent;
  border-radius: 8px;
  background: transparent;
  padding: 9px 11px;
  cursor: pointer;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  text-align: left;
  transition: background 90ms ease, border-color 90ms ease;
}

.bs-qi-row:hover {
  background: var(--bg-hover);
}

.bs-qi-row.is-active {
  background: var(--bg-active);
  border-color: rgba(var(--accent-rgb), 0.2);
  border-left-color: var(--accent);
}

.bs-qi-row-direct {
  border-top: 1px dashed var(--border-subtle);
  margin-top: 3px;
}

.bs-qi-row-direct.is-active {
  border-top-style: solid;
}

.bs-qi-row-main {
  min-width: 0;
  flex: 1;
  display: flex;
  flex-direction: column;
  gap: 3px;
}

.bs-qi-row-title-line {
  display: flex;
  align-items: baseline;
  gap: 8px;
  min-width: 0;
}

.bs-qi-row-name {
  font-size: 13px;
  font-weight: 600;
  color: var(--ink-primary);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-qi-row-formula {
  font-family: var(--font-chem);
  font-size: 11px;
  color: var(--ink-muted);
  flex-shrink: 0;
}

.bs-qi-row-smiles {
  font-family: var(--font-mono);
  font-size: 11px;
  color: var(--ink-muted);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-qi-row-meta {
  display: flex;
  align-items: center;
  gap: 6px;
  flex-shrink: 0;
}

.bs-qi-pill {
  font-size: 10.5px;
  font-weight: 600;
  padding: 2px 7px;
  border-radius: 999px;
  border: 1px solid transparent;
  line-height: 1.3;
  white-space: nowrap;
}

.bs-qi-cas {
  font-family: var(--font-mono);
  font-size: 10.5px;
  padding: 2px 6px;
  border-radius: 5px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-qi-empty {
  padding: 26px 18px;
  text-align: center;
  display: flex;
  flex-direction: column;
  align-items: center;
  gap: 10px;
}

.bs-qi-empty-title {
  font-size: 12.5px;
  font-weight: 500;
  color: var(--ink-secondary);
}

.bs-qi-empty-chips {
  display: flex;
  flex-wrap: wrap;
  justify-content: center;
  gap: 6px;
}

.bs-qi-chip {
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  border-radius: 999px;
  padding: 4px 10px;
  font-family: var(--font-mono);
  font-size: 11px;
  cursor: pointer;
  transition: border-color 100ms ease, background 100ms ease, color 100ms ease;
}

.bs-qi-chip:hover {
  border-color: var(--accent);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-qi-cat-bar {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
  padding: 10px 14px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-qi-cat-pill {
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  border-radius: 999px;
  padding: 4px 10px;
  font-size: 11.5px;
  font-weight: 500;
  line-height: 1.2;
  cursor: pointer;
  transition: background 100ms ease, color 100ms ease, border-color 100ms ease;
}

.bs-qi-cat-pill:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
  border-color: var(--border-strong);
}

.bs-qi-cat-pill.is-active {
  background: var(--accent);
  color: var(--ink-on-accent);
  border-color: var(--accent);
  font-weight: 600;
}

.bs-qi-tpl-grid-wrap {
  max-height: 344px;
  overflow-y: auto;
  padding: 12px 14px;
}

.bs-qi-tpl-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 9px;
}

@media (max-width: 600px) {
  .bs-qi-tpl-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

@media (max-width: 400px) {
  .bs-qi-tpl-grid {
    grid-template-columns: 1fr;
  }
}

.bs-qi-tpl-card {
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  border-radius: 10px;
  padding: 10px 11px;
  cursor: pointer;
  text-align: left;
  display: flex;
  flex-direction: column;
  gap: 6px;
  transition: border-color 110ms ease, background 110ms ease, transform 110ms ease, box-shadow 110ms ease;
}

.bs-qi-tpl-card:hover,
.bs-qi-tpl-card:focus-visible {
  outline: none;
  border-color: var(--accent);
  background: var(--bg-elevated);
  box-shadow: 0 4px 14px rgba(var(--shadow-rgb), 0.1);
  transform: translateY(-1px);
}

.bs-qi-tpl-top {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
}

.bs-qi-tpl-abbr {
  font-family: var(--font-mono);
  font-size: 11.5px;
  font-weight: 600;
  padding: 2px 7px;
  border-radius: 6px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.22);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
  max-width: 68%;
}

.bs-qi-tpl-formula {
  font-family: var(--font-chem);
  font-size: 10.5px;
  color: var(--ink-muted);
  white-space: nowrap;
  flex-shrink: 0;
}

.bs-qi-tpl-name {
  font-size: 12px;
  font-weight: 600;
  color: var(--ink-primary);
  line-height: 1.3;
  display: -webkit-box;
  -webkit-line-clamp: 2;
  -webkit-box-orient: vertical;
  overflow: hidden;
}

.bs-qi-tpl-foot {
  margin-top: auto;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  font-size: 10.5px;
  color: var(--ink-muted);
}

.bs-qi-tpl-cta {
  color: var(--accent-ink);
  font-weight: 600;
  opacity: 0;
  transition: opacity 100ms ease;
}

.bs-qi-tpl-card:hover .bs-qi-tpl-cta,
.bs-qi-tpl-card:focus-visible .bs-qi-tpl-cta {
  opacity: 1;
}

.bs-qi-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 10px 14px;
  background: var(--bg-panel);
  border-top: 1px solid var(--border-subtle);
  flex-wrap: wrap;
}

.bs-qi-hints {
  display: flex;
  align-items: center;
  gap: 10px;
  font-size: 11px;
  color: var(--ink-muted);
  flex-wrap: wrap;
}

.bs-qi-hint-item {
  display: inline-flex;
  align-items: center;
  gap: 4px;
}

.bs-qi-actions {
  display: flex;
  align-items: center;
  gap: 7px;
  margin-left: auto;
}

.bs-qi-btn-secondary {
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  border-radius: 7px;
  padding: 5px 10px;
  font-size: 11.5px;
  font-weight: 500;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 6px;
  transition: background 100ms ease, border-color 100ms ease;
}

.bs-qi-btn-secondary:hover:not(:disabled) {
  background: var(--bg-hover);
}

.bs-qi-btn-primary {
  border: 1px solid var(--accent);
  background: var(--accent);
  color: var(--ink-on-accent);
  border-radius: 7px;
  padding: 5px 11px;
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 6px;
  transition: background 100ms ease, border-color 100ms ease;
}

.bs-qi-btn-primary:hover:not(:disabled) {
  background: var(--accent-strong);
  border-color: var(--accent-strong);
}

.bs-qi-btn-primary kbd {
  background: rgba(255, 255, 255, 0.18);
  border-color: rgba(255, 255, 255, 0.34);
  color: var(--ink-on-accent);
}
`;

export const QuickInsertModal: React.FC<QuickInsertModalProps> = ({
  open,
  initialTab = "search",
  activeTab: controlledActiveTab,
  onActiveTabChange,
  initialQuery = "",
  results,
  templates,
  loading = false,
  error = null,
  searchDebounceMs = 140,
  onClose,
  onSearch,
  onInsert,
  onSelectTemplate,
}) => {
  const [uncontrolledTab, setUncontrolledTab] = useState<QuickInsertTab>(initialTab);
  const activeTab: QuickInsertTab =
    controlledActiveTab !== undefined
      ? controlledActiveTab === "templates"
        ? "templates"
        : "search"
      : uncontrolledTab;
  const setActiveTab = useCallback(
    (next: QuickInsertTab) => {
      if (controlledActiveTab === undefined) {
        setUncontrolledTab(next);
      }
      onActiveTabChange?.(next === "templates" ? "templates" : "name");
    },
    [controlledActiveTab, onActiveTabChange],
  );
  const [query, setQuery] = useState<string>(initialQuery);
  const [activeIndex, setActiveIndex] = useState<number>(0);
  const [templateCategory, setTemplateCategory] = useState<TemplateCategory>("All");
  const [templateFilter, setTemplateFilter] = useState<string>("");
  const [submitting, setSubmitting] = useState<boolean>(false);
  const [localError, setLocalError] = useState<string | null>(null);

  const searchInputRef = useRef<HTMLInputElement | null>(null);
  const templateInputRef = useRef<HTMLInputElement | null>(null);
  const listRef = useRef<HTMLDivElement | null>(null);
  const onSearchRef = useRef(onSearch);
  onSearchRef.current = onSearch;

  const listboxId = useId();
  const searchTabId = useId();
  const templatesTabId = useId();
  const searchPanelId = useId();
  const templatesPanelId = useId();

  // Reset transient state when opened.
  useEffect(() => {
    if (!open) return;
    if (controlledActiveTab === undefined) {
      setUncontrolledTab(initialTab);
    }
    setQuery(initialQuery);
    setActiveIndex(0);
    setTemplateCategory("All");
    setTemplateFilter("");
    setSubmitting(false);
    setLocalError(null);
  }, [open, initialTab, initialQuery]);

  // Autofocus the active tab's input whenever the modal opens or tab switches.
  useEffect(() => {
    if (!open) return;
    const timer = window.setTimeout(() => {
      if (activeTab === "search") {
        searchInputRef.current?.focus();
      } else {
        templateInputRef.current?.focus();
      }
    }, 0);
    return () => window.clearTimeout(timer);
  }, [open, activeTab]);

  // Debounced onSearch callback for the Name / CAS / SMILES omnibar.
  useEffect(() => {
    if (!open || activeTab !== "search") return;
    const trimmed = query.trim();
    if (trimmed.length === 0) {
      onSearchRef.current("");
      return;
    }
    const handle = window.setTimeout(() => {
      onSearchRef.current(trimmed);
    }, Math.max(0, searchDebounceMs));
    return () => window.clearTimeout(handle);
  }, [open, activeTab, query, searchDebounceMs]);

  // Build unified selectable rows: autocomplete hits + direct SMILES/IUPAC parse row when query is non-empty.
  const searchRows = useMemo<readonly SearchRowItem[]>(() => {
    const trimmed = query.trim();
    const hitRows: SearchRowItem[] = results.map((hit, idx) => ({
      kind: "hit",
      key: hit.id ?? `${hit.name}:${hit.smiles}:${idx}`,
      hit,
    }));
    if (trimmed.length > 0) {
      hitRows.push({
        kind: "direct",
        key: `direct:${trimmed}`,
        rawQuery: trimmed,
      });
    }
    return hitRows;
  }, [results, query]);

  // Keep activeIndex in bounds whenever results change.
  useEffect(() => {
    setActiveIndex((prev) => {
      if (searchRows.length === 0) return 0;
      return prev >= searchRows.length ? 0 : prev;
    });
  }, [searchRows]);

  // Smoothly scroll the keyboard-highlighted row into view.
  useEffect(() => {
    if (!open || activeTab !== "search") return;
    const activeEl = listRef.current?.querySelector<HTMLElement>(".bs-qi-row.is-active");
    activeEl?.scrollIntoView({ block: "nearest" });
  }, [activeIndex, open, activeTab, searchRows]);

  // Global Esc & ⌘1/⌘2 tab switching while modal is open.
  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
        return;
      }
      if ((e.metaKey || e.ctrlKey) && e.key === "1") {
        e.preventDefault();
        e.stopPropagation();
        setActiveTab("search");
      } else if ((e.metaKey || e.ctrlKey) && e.key === "2") {
        e.preventDefault();
        e.stopPropagation();
        setActiveTab("templates");
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose, setActiveTab]);

  const effectiveTemplates = useMemo<readonly ChemTemplateDto[]>(
    () => (templates && templates.length > 0 ? templates : DEFAULT_CHEM_TEMPLATES),
    [templates],
  );

  const filteredTemplates = useMemo<readonly ChemTemplateDto[]>(() => {
    const q = templateFilter.trim().toLowerCase();
    return effectiveTemplates.filter((tpl) => {
      if (
        templateCategory !== "All" &&
        tpl.category.trim().toLowerCase() !== templateCategory.toLowerCase()
      ) {
        return false;
      }
      if (!q) return true;
      return (
        tpl.abbr.toLowerCase().includes(q) ||
        tpl.name.toLowerCase().includes(q) ||
        tpl.category.toLowerCase().includes(q) ||
        (tpl.formula ?? "").toLowerCase().includes(q) ||
        (tpl.description ?? "").toLowerCase().includes(q)
      );
    });
  }, [effectiveTemplates, templateCategory, templateFilter]);

  const commitRow = useCallback(
    async (row: SearchRowItem | undefined, mode: QuickInsertMode): Promise<void> => {
      if (!row || submitting) return;
      setSubmitting(true);
      setLocalError(null);
      try {
        if (row.kind === "hit") {
          await onInsert({
            kind: "hit",
            query: row.hit.smiles,
            label: row.hit.name,
            smiles: row.hit.smiles,
            cas: row.hit.cas ?? null,
            mode,
          });
        } else {
          await onInsert({
            kind: "direct",
            query: row.rawQuery,
            label: row.rawQuery,
            mode,
          });
        }
        onClose();
      } catch (err) {
        setLocalError(err instanceof Error ? err.message : "Failed to insert structure.");
      } finally {
        setSubmitting(false);
      }
    },
    [onInsert, onClose, submitting],
  );

  const commitTemplate = useCallback(
    async (tpl: ChemTemplateDto, mode: QuickInsertMode): Promise<void> => {
      if (submitting) return;
      setSubmitting(true);
      setLocalError(null);
      try {
        if (onSelectTemplate) {
          await onSelectTemplate(tpl, mode);
        } else {
          await onInsert({
            kind: "template",
            query: tpl.smiles,
            label: `${tpl.abbr} (${tpl.name})`,
            smiles: tpl.smiles,
            templateId: tpl.id,
            mode,
          });
        }
        onClose();
      } catch (err) {
        setLocalError(err instanceof Error ? err.message : "Failed to insert template.");
      } finally {
        setSubmitting(false);
      }
    },
    [onInsert, onSelectTemplate, onClose, submitting],
  );

  if (!open) return null;

  const selectedRow = searchRows[activeIndex] ?? searchRows[0];
  const displayError = error ?? localError;

  return (
    <div className="bs-qi-backdrop" onClick={onClose}>
      <style>{SCOPED_STYLES}</style>
      <div
        className="bs-qi-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="Quick Insert Structure or Template"
        onClick={(e) => e.stopPropagation()}
      >
        <header className="bs-qi-header">
          <div className="bs-qi-tabs" role="tablist" aria-label="Quick Insert mode">
            <button
              id={searchTabId}
              type="button"
              role="tab"
              aria-selected={activeTab === "search"}
              aria-controls={searchPanelId}
              className={`bs-qi-tab ${activeTab === "search" ? "is-active" : ""}`}
              onClick={() => {
                setLocalError(null);
                setActiveTab("search");
              }}
            >
              <svg
                width="13"
                height="13"
                viewBox="0 0 20 20"
                fill="none"
                stroke="currentColor"
                strokeWidth="1.7"
                strokeLinecap="round"
                strokeLinejoin="round"
                aria-hidden="true"
              >
                <circle cx="9" cy="9" r="5.5" />
                <line x1="13.2" y1="13.2" x2="17" y2="17" />
              </svg>
              <span>Name / CAS / SMILES</span>
              <kbd className="bs-qi-tab-kbd">⌘1</kbd>
            </button>
            <button
              id={templatesTabId}
              type="button"
              role="tab"
              aria-selected={activeTab === "templates"}
              aria-controls={templatesPanelId}
              className={`bs-qi-tab ${activeTab === "templates" ? "is-active" : ""}`}
              onClick={() => {
                setLocalError(null);
                setActiveTab("templates");
              }}
            >
              <svg
                width="13"
                height="13"
                viewBox="0 0 20 20"
                fill="none"
                stroke="currentColor"
                strokeWidth="1.6"
                strokeLinecap="round"
                strokeLinejoin="round"
                aria-hidden="true"
              >
                <polygon points="10,2.8 16,6.3 16,13.7 10,17.2 4,13.7 4,6.3" />
                <circle cx="10" cy="10" r="2.4" />
              </svg>
              <span>Templates</span>
              <span className="bs-qi-tab-count">{effectiveTemplates.length}</span>
              <kbd className="bs-qi-tab-kbd">⌘2</kbd>
            </button>
          </div>

          <div className="bs-qi-header-right">
            <kbd title="Quick Insert shortcut">⇧⌘N</kbd>
            <button
              type="button"
              className="bs-qi-close"
              onClick={onClose}
              aria-label="Close Quick Insert modal"
              title="Close (Esc)"
            >
              ×
            </button>
          </div>
        </header>

        {activeTab === "search" ? (
          <div id={searchPanelId} role="tabpanel" aria-labelledby={searchTabId}>
            <div className="bs-qi-search-wrap">
              <span className="bs-qi-search-icon" aria-hidden="true">
                <svg
                  width="15"
                  height="15"
                  viewBox="0 0 20 20"
                  fill="none"
                  stroke="currentColor"
                  strokeWidth="1.75"
                  strokeLinecap="round"
                  strokeLinejoin="round"
                >
                  <circle cx="9" cy="9" r="5.8" />
                  <line x1="13.5" y1="13.5" x2="17.2" y2="17.2" />
                </svg>
              </span>
              <input
                ref={searchInputRef}
                type="text"
                className="bs-qi-input"
                autoFocus
                role="combobox"
                aria-expanded={searchRows.length > 0}
                aria-controls={listboxId}
                aria-activedescendant={
                  selectedRow ? `${listboxId}-opt-${activeIndex}` : undefined
                }
                aria-autocomplete="list"
                value={query}
                onChange={(e) => {
                  setQuery(e.target.value);
                  setActiveIndex(0);
                  setLocalError(null);
                }}
                onKeyDown={(e) => {
                  if (e.key === "ArrowDown") {
                    e.preventDefault();
                    setActiveIndex((idx) =>
                      searchRows.length > 0 ? (idx + 1) % searchRows.length : 0,
                    );
                  } else if (e.key === "ArrowUp") {
                    e.preventDefault();
                    setActiveIndex((idx) =>
                      searchRows.length > 0
                        ? (idx - 1 + searchRows.length) % searchRows.length
                        : 0,
                    );
                  } else if (e.key === "Enter") {
                    e.preventDefault();
                    const mode: QuickInsertMode = e.shiftKey ? "replace" : "insert";
                    void commitRow(selectedRow, mode);
                  }
                }}
                placeholder="Type a name (aspirin, 4-bromoanisole), CAS (50-78-2), or SMILES…"
              />
              {loading && <span className="bs-qi-status-pill">Searching…</span>}
              {query.length > 0 && (
                <button
                  type="button"
                  className="bs-qi-clear-btn"
                  aria-label="Clear search query"
                  onClick={() => {
                    setQuery("");
                    setActiveIndex(0);
                    searchInputRef.current?.focus();
                  }}
                >
                  ×
                </button>
              )}
            </div>

            {displayError && (
              <div className="bs-qi-error" role="alert">
                <span>{displayError}</span>
              </div>
            )}

            <div
              id={listboxId}
              ref={listRef}
              className="bs-qi-list"
              role="listbox"
              aria-label="Structure matches"
            >
              {searchRows.length === 0 ? (
                <div className="bs-qi-empty">
                  <div className="bs-qi-empty-title">
                    Search BondSmith’s offline chemical index by common name, IUPAC name, CAS number, or SMILES.
                  </div>
                  <div className="bs-qi-empty-chips">
                    {QUICK_EXAMPLES.map((sample) => (
                      <button
                        key={sample}
                        type="button"
                        className="bs-qi-chip"
                        onClick={() => {
                          setQuery(sample);
                          setActiveIndex(0);
                          searchInputRef.current?.focus();
                        }}
                      >
                        {sample}
                      </button>
                    ))}
                  </div>
                </div>
              ) : (
                searchRows.map((row, idx) => {
                  const isActive = idx === activeIndex;
                  if (row.kind === "hit") {
                    const tone = getCategoryPillTone(row.hit.category);
                    return (
                      <button
                        key={row.key}
                        id={`${listboxId}-opt-${idx}`}
                        type="button"
                        role="option"
                        aria-selected={isActive}
                        className={`bs-qi-row ${isActive ? "is-active" : ""}`}
                        onMouseEnter={() => setActiveIndex(idx)}
                        onClick={(e) =>
                          void commitRow(row, e.shiftKey ? "replace" : "insert")
                        }
                      >
                        <div className="bs-qi-row-main">
                          <div className="bs-qi-row-title-line">
                            <span className="bs-qi-row-name">{row.hit.name}</span>
                            {(row.hit.formula ||
                              (typeof row.hit.mw === "number" && Number.isFinite(row.hit.mw))) && (
                              <span className="bs-qi-row-formula">
                                {row.hit.formula && renderFormula(row.hit.formula)}
                                {typeof row.hit.mw === "number" && Number.isFinite(row.hit.mw) && (
                                  <>
                                    {row.hit.formula ? " · " : ""}
                                    {row.hit.mw.toFixed(1)} g/mol
                                  </>
                                )}
                              </span>
                            )}
                          </div>
                          <span className="bs-qi-row-smiles" title={row.hit.smiles}>
                            {row.hit.smiles}
                          </span>
                        </div>
                        <div className="bs-qi-row-meta">
                          {row.hit.cas && (
                            <span className="bs-qi-cas" title={`CAS Registry ${row.hit.cas}`}>
                              {row.hit.cas}
                            </span>
                          )}
                          <span
                            className="bs-qi-pill"
                            style={{
                              background: tone.bg,
                              color: tone.color,
                              borderColor: tone.border,
                            }}
                          >
                            {row.hit.category}
                          </span>
                        </div>
                      </button>
                    );
                  }

                  return (
                    <button
                      key={row.key}
                      id={`${listboxId}-opt-${idx}`}
                      type="button"
                      role="option"
                      aria-selected={isActive}
                      className={`bs-qi-row bs-qi-row-direct ${isActive ? "is-active" : ""}`}
                      onMouseEnter={() => setActiveIndex(idx)}
                      onClick={(e) =>
                        void commitRow(row, e.shiftKey ? "replace" : "insert")
                      }
                    >
                      <div className="bs-qi-row-main">
                        <div className="bs-qi-row-title-line">
                          <span className="bs-qi-row-name">
                            Insert directly as SMILES / IUPAC
                          </span>
                        </div>
                        <span className="bs-qi-row-smiles" title={row.rawQuery}>
                          {row.rawQuery}
                        </span>
                      </div>
                      <div className="bs-qi-row-meta">
                        <span
                          className="bs-qi-pill"
                          style={{
                            background: "var(--accent-tint)",
                            color: "var(--accent-ink)",
                            borderColor: "rgba(var(--accent-rgb), 0.24)",
                          }}
                        >
                          Offline IUPAC / RDKit
                        </span>
                      </div>
                    </button>
                  );
                })
              )}
            </div>

            <footer className="bs-qi-footer">
              <div className="bs-qi-hints" aria-hidden="true">
                <span className="bs-qi-hint-item">
                  <kbd>↑</kbd>
                  <kbd>↓</kbd> Navigate
                </span>
                <span className="bs-qi-hint-item">
                  <kbd>Esc</kbd> Close
                </span>
              </div>
              <div className="bs-qi-actions">
                <button
                  type="button"
                  className="bs-qi-btn-secondary"
                  disabled={!selectedRow || submitting}
                  onClick={() => void commitRow(selectedRow, "replace")}
                >
                  <span>Replace Canvas</span>
                  <kbd>⇧↵</kbd>
                </button>
                <button
                  type="button"
                  className="bs-qi-btn-primary"
                  disabled={!selectedRow || submitting}
                  onClick={() => void commitRow(selectedRow, "insert")}
                >
                  <span>{submitting ? "Inserting…" : "Insert on Canvas"}</span>
                  <kbd>↵</kbd>
                </button>
              </div>
            </footer>
          </div>
        ) : (
          <div id={templatesPanelId} role="tabpanel" aria-labelledby={templatesTabId}>
            <div className="bs-qi-search-wrap">
              <span className="bs-qi-search-icon" aria-hidden="true">
                <svg
                  width="15"
                  height="15"
                  viewBox="0 0 20 20"
                  fill="none"
                  stroke="currentColor"
                  strokeWidth="1.75"
                  strokeLinecap="round"
                  strokeLinejoin="round"
                >
                  <circle cx="9" cy="9" r="5.8" />
                  <line x1="13.5" y1="13.5" x2="17.2" y2="17.2" />
                </svg>
              </span>
              <input
                ref={templateInputRef}
                type="text"
                className="bs-qi-input"
                value={templateFilter}
                onChange={(e) => {
                  setTemplateFilter(e.target.value);
                  setLocalError(null);
                }}
                onKeyDown={(e) => {
                  if (e.key === "Enter" && filteredTemplates.length > 0) {
                    e.preventDefault();
                    const first = filteredTemplates[0];
                    if (first) {
                      void commitTemplate(first, e.shiftKey ? "replace" : "insert");
                    }
                  }
                }}
                placeholder="Filter templates by abbreviation, name, or formula (Boc, BINAP, Adamantane…)"
                aria-label="Filter templates"
              />
              {templateFilter.length > 0 && (
                <button
                  type="button"
                  className="bs-qi-clear-btn"
                  aria-label="Clear template filter"
                  onClick={() => {
                    setTemplateFilter("");
                    templateInputRef.current?.focus();
                  }}
                >
                  ×
                </button>
              )}
            </div>

            <div className="bs-qi-cat-bar" role="tablist" aria-label="Template categories">
              {TEMPLATE_CATEGORIES.map((cat) => {
                const active = templateCategory === cat;
                return (
                  <button
                    key={cat}
                    type="button"
                    role="tab"
                    aria-selected={active}
                    className={`bs-qi-cat-pill ${active ? "is-active" : ""}`}
                    onClick={() => setTemplateCategory(cat)}
                  >
                    {cat}
                  </button>
                );
              })}
            </div>

            {displayError && (
              <div className="bs-qi-error" role="alert">
                <span>{displayError}</span>
              </div>
            )}

            <div className="bs-qi-tpl-grid-wrap">
              {filteredTemplates.length === 0 ? (
                <div className="bs-qi-empty">
                  <div className="bs-qi-empty-title">
                    No templates match “{templateFilter}”
                    {templateCategory !== "All" ? ` in ${templateCategory}` : ""}.
                  </div>
                  <button
                    type="button"
                    className="bs-qi-chip"
                    onClick={() => {
                      setTemplateCategory("All");
                      setTemplateFilter("");
                    }}
                  >
                    Reset filters
                  </button>
                </div>
              ) : (
                <div className="bs-qi-tpl-grid" role="list" aria-label="Chemical templates">
                  {filteredTemplates.map((tpl) => (
                    <button
                      key={tpl.id}
                      type="button"
                      role="listitem"
                      className="bs-qi-tpl-card"
                      disabled={submitting}
                      title={
                        tpl.description
                          ? `${tpl.name} - ${tpl.description}\nClick to insert · Shift+Click to replace canvas`
                          : `${tpl.name}\nClick to insert · Shift+Click to replace canvas`
                      }
                      onClick={(e) =>
                        void commitTemplate(tpl, e.shiftKey ? "replace" : "insert")
                      }
                    >
                      <div className="bs-qi-tpl-top">
                        <span className="bs-qi-tpl-abbr">{tpl.abbr}</span>
                        {tpl.formula && (
                          <span className="bs-qi-tpl-formula">
                            {renderFormula(tpl.formula)}
                          </span>
                        )}
                      </div>
                      <span className="bs-qi-tpl-name">{tpl.name}</span>
                      <div className="bs-qi-tpl-foot">
                        <span>{tpl.category}</span>
                        <span className="bs-qi-tpl-cta">Insert →</span>
                      </div>
                    </button>
                  ))}
                </div>
              )}
            </div>

            <footer className="bs-qi-footer">
              <div className="bs-qi-hints">
                <span>
                  {filteredTemplates.length} of {effectiveTemplates.length} templates
                </span>
                <span>·</span>
                <span>↵ Insert first · ⇧↵ Replace · Click or ⇧Click card</span>
              </div>
              <div className="bs-qi-hints" aria-hidden="true">
                <span className="bs-qi-hint-item">
                  <kbd>Esc</kbd> Close
                </span>
              </div>
            </footer>
          </div>
        )}
      </div>
    </div>
  );
};

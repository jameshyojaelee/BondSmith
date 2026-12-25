import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import { formatChemTypography } from "./MarkdownChem";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

// ---------------------------------------------------------------------------------------------
// Exported Types & Wire DTOs (1:1 aligned with crates/spectra-io/src/adductome.rs)
// ---------------------------------------------------------------------------------------------

export type AdductomicsTabId = "build_adduct" | "screen_mzml";

export type NucleophileCategory = "protein_peptide" | "dna_rna" | "custom";

export type NucleophileSiteId =
  | "CysSh"
  | "Glutathione"
  | "LysNh2"
  | "HisN"
  | "ArgGuanidino"
  | "NTermNh2"
  | "TyrOh"
  | "SerOh"
  | "DgN2"
  | "DgN7"
  | "DgN7Depurinated"
  | "DgO6"
  | "DaN6"
  | "DcN4"
  | "DtO4"
  | "RgN7"
  | "RaN6"
  | "RcN4";

export type ElectrophileCategory =
  | "oxidative_stress"
  | "microplastics_additives"
  | "probes_crosslinkers"
  | "custom";

export type AdductMechanismId =
  | "michael_addition"
  | "epoxide_ring_opening"
  | "schiff_base"
  | "acylation"
  | "sn2_alkylation"
  | "crosslink";

export type EsiChargeStateId =
  | "MH+"
  | "M2H2+"
  | "M3H3+"
  | "M4H4+"
  | "M5H5+"
  | "M6H6+"
  | "MNa+"
  | "M-H-";

export type AdductPolarity = "positive" | "negative";

export type AdductConfidenceTier = "tier1_confirmed" | "tier2_putative" | "tier3_ms1_only";

export type AdductPanelId =
  | "dna_adductome"
  | "microplastic_polymer_additives"
  | "oxidative_lipid_stress"
  | "protein_cysteine_probes";

export interface AdductBuildRequest {
  readonly nucleophile_id: string;
  readonly nucleophile_label?: string | null;
  readonly custom_nucleophile_formula?: string | null;
  readonly electrophile_id: string;
  readonly electrophile_label?: string | null;
  readonly custom_electrophile_formula?: string | null;
  readonly mechanism: AdductMechanismId;
  /** Neutral leaving/bridging group formula for acylation, SN2, or crosslink (empty = +0). */
  readonly leaving_group?: string | null;
  /** Electrophile equivalents added (1..=6, default 1). */
  readonly stoichiometry: number;
  /** Maximum isotopologue offset above M (0..=8, default 8). */
  readonly max_isotope_offset: number;
  readonly charge_states?: readonly EsiChargeStateId[];
}

export interface AdductEsiIonDto {
  readonly charge_state: EsiChargeStateId;
  readonly adduct_label: string;
  readonly polarity: AdductPolarity;
  /** Signed integer charge (+1..=+6 for positive ESI, -1 for [M-H]-). */
  readonly charge: number;
  readonly mz: number;
}

export interface AdductIsotopePeakDto {
  /** Signed nominal offset relative to the monoisotopic peak (-1 for 194Pt/10B, 0 for M, +1..+8). */
  readonly nominal_offset: number;
  readonly offset_label: string;
  readonly mz: number;
  readonly relative_intensity: number;
  readonly probability: number;
}

export interface AdductDiagnosticFragmentDto {
  readonly label: string;
  readonly kind: "neutral_loss" | "product_ion";
  /** Always a positive magnitude (Da for neutral_loss, m/z for product_ion). */
  readonly target_da_or_mz: number;
  readonly polarity: AdductPolarity | "unknown";
  readonly is_signature: boolean;
  readonly formula_loss_or_ion?: string | null;
  readonly diagnostic_note: string;
}

export interface AdductBuildResult {
  readonly ok: boolean;
  readonly adduct_id: string;
  readonly display_name: string;
  readonly nucleophile_id: string;
  readonly nucleophile_label: string;
  readonly electrophile_id: string;
  readonly electrophile_label: string;
  readonly stoichiometry: number;
  readonly mechanism: AdductMechanismId;
  readonly mechanism_label: string;
  readonly adduct_formula_hill: string;
  readonly delta_mass_da: number;
  readonly monoisotopic_neutral_mass: number;
  readonly average_molecular_weight: number;
  readonly smiles?: string | null;
  readonly esi_ladder: readonly AdductEsiIonDto[];
  readonly isotope_envelope: readonly AdductIsotopePeakDto[];
  readonly diagnostic_fragments: readonly AdductDiagnosticFragmentDto[];
  readonly warnings?: readonly string[];
  readonly error?: string | null;
}

export interface AdductPanelTargetDto {
  readonly target_id: string;
  readonly name: string;
  readonly source_panel: AdductPanelId | "custom";
  readonly nucleophile_id: string;
  readonly nucleophile_label: string;
  readonly electrophile_id: string;
  readonly electrophile_label: string;
  readonly mechanism: AdductMechanismId;
  readonly leaving_group?: string | null;
  readonly formula_hill: string;
  readonly monoisotopic_neutral_mass: number;
  readonly target_mz_pos: number;
  readonly target_mz_neg: number | null;
  /** Positive neutral-loss magnitudes in Da. */
  readonly diagnostic_neutral_losses_da: readonly number[];
  readonly diagnostic_product_ions_mz: readonly number[];
  readonly enabled: boolean;
}

export interface AdductScreenRequest {
  readonly mzml_path?: string | null;
  readonly polarity: AdductPolarity;
  readonly ms1_ppm_tol: number;
  readonly ms2_ppm_tol: number;
  readonly min_isotope_cosine: number;
  readonly targets: readonly AdductPanelTargetDto[];
}

export interface MatchedMs2DiagnosticDto {
  readonly rule_label: string;
  readonly kind: "neutral_loss" | "product_ion";
  readonly is_signature: boolean;
  readonly expected_da_or_mz: number;
  readonly observed_da_or_mz: number;
  readonly error_ppm: number;
}

export interface AdductScreenHitDto {
  readonly hit_id: string;
  readonly target_id: string;
  readonly adduct_name: string;
  readonly adduct_formula_hill: string;
  readonly charge_label: string;
  readonly confidence_tier: AdductConfidenceTier;
  readonly apex_rt_min: number;
  readonly theoretical_mz: number;
  readonly observed_mz: number;
  readonly ms1_error_ppm: number;
  readonly isotope_cosine: number;
  readonly apex_intensity: number;
  readonly matched_ms2_diagnostics: readonly MatchedMs2DiagnosticDto[];
  readonly polarity: AdductPolarity;
}

export interface AdductScreenResult {
  readonly ok: boolean;
  readonly mzml_path?: string | null;
  readonly polarity: AdductPolarity;
  readonly candidates_screened: number;
  readonly elapsed_ms?: number | null;
  readonly ms1_scan_count?: number;
  readonly ms2_scan_count?: number;
  readonly tier1_confirmed_count?: number;
  readonly tier2_putative_count?: number;
  readonly tier3_ms1_only_count?: number;
  readonly hits: readonly AdductScreenHitDto[];
  readonly warnings?: readonly string[];
  readonly summary?: string;
  readonly error?: string | null;
  readonly is_demo?: boolean;
  readonly screened_ms1_ppm_tol?: number;
}

export interface AdductCanvasInsertPayload {
  readonly display_name: string;
  readonly formula_hill: string;
  readonly monoisotopic_neutral_mass: number;
  readonly delta_mass_da: number;
  readonly smiles?: string | null;
  readonly mechanism: AdductMechanismId;
}

export interface AdductEicPlotRequest {
  readonly hit_id: string;
  readonly adduct_name: string;
  readonly charge_label: string;
  readonly target_mz: number;
  readonly observed_mz: number;
  readonly tol_ppm: number;
  readonly apex_rt_min: number;
  readonly polarity: AdductPolarity;
  readonly mzml_path?: string | null;
}

export interface AdductomicsModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly activeMzmlPath?: string | null;
  readonly hasActiveMzml?: boolean;
  readonly onBuildAdduct?: (req: AdductBuildRequest) => Promise<AdductBuildResult>;
  readonly onScreenMzml?: (req: AdductScreenRequest) => Promise<AdductScreenResult>;
  readonly onInsertAdductOnCanvas?: (
    payload: AdductCanvasInsertPayload,
  ) => void | boolean | Promise<void | boolean>;
  readonly onPlotAdductEic?: (
    payload: AdductEicPlotRequest,
  ) => void | boolean | Promise<void | boolean>;
}

// ---------------------------------------------------------------------------------------------
// Elemental Masses, Isotope Distributions & Chemical Catalogs (exact parity with adductome.rs)
// ---------------------------------------------------------------------------------------------

export const MAX_FORMULA_LEN = 256;
export const MAX_FORMULA_DEPTH = 8;
export const MAX_TOTAL_ATOMS = 50_000;
export const MAX_ISOTOPE_OFFSET = 8;
export const MAX_SCREEN_CANDIDATES = 256;
const MIN_ISOTOPE_RELATIVE_INTENSITY = 0.05;
const MAX_CONVOLUTION_BINS = 64;

const PROTON_MASS = 1.007276466621;
const SODIUM_ION_MASS = 22.989220702;

type ElementSymbol =
  | "C"
  | "H"
  | "N"
  | "O"
  | "S"
  | "P"
  | "F"
  | "Cl"
  | "Br"
  | "I"
  | "Si"
  | "B"
  | "Na"
  | "K"
  | "Pt"
  | "Se"
  | "D"
  | "[13C]"
  | "[15N]";

interface IsotopeSpec {
  readonly shift: number;
  readonly mass: number;
  readonly abundance: number;
}

const MONO_MASS: Readonly<Record<ElementSymbol, number>> = {
  C: 12.0,
  H: 1.00782503223,
  N: 14.00307400443,
  O: 15.99491461957,
  S: 31.9720711744,
  P: 30.97376199842,
  F: 18.99840316273,
  Cl: 34.968852682,
  Br: 78.9183376,
  I: 126.9044719,
  Si: 27.97692653465,
  B: 11.00930536,
  Na: 22.989769282,
  K: 38.9637064864,
  Pt: 194.9647911, // 195Pt most abundant natural isotope (exact match to adductome.rs)
  Se: 79.9165218, // 80Se most abundant natural isotope
  D: 2.01410177812,
  "[13C]": 13.00335483507,
  "[15N]": 15.00010889888,
};

const AVG_ATOMIC_WEIGHT: Readonly<Record<ElementSymbol, number>> = {
  C: 12.0107,
  H: 1.00794,
  N: 14.0067,
  O: 15.9994,
  S: 32.065,
  P: 30.973762,
  F: 18.998403,
  Cl: 35.453,
  Br: 79.904,
  I: 126.90447,
  Si: 28.0855,
  B: 10.811,
  Na: 22.989769,
  K: 39.0983,
  Pt: 195.084,
  Se: 78.971,
  D: 2.01410178,
  "[13C]": 13.00335484,
  "[15N]": 15.0001089,
};

const ELEMENT_ISOTOPES: Readonly<Record<ElementSymbol, readonly IsotopeSpec[]>> = {
  C: [
    { shift: 0, mass: 12.0, abundance: 0.9893 },
    { shift: 1, mass: 13.00335483507, abundance: 0.0107 },
  ],
  H: [
    { shift: 0, mass: 1.00782503223, abundance: 0.999885 },
    { shift: 1, mass: 2.01410177812, abundance: 0.000115 },
  ],
  N: [
    { shift: 0, mass: 14.00307400443, abundance: 0.99636 },
    { shift: 1, mass: 15.00010889888, abundance: 0.00364 },
  ],
  O: [
    { shift: 0, mass: 15.99491461957, abundance: 0.99757 },
    { shift: 1, mass: 16.9991317565, abundance: 0.00038 },
    { shift: 2, mass: 17.99915961286, abundance: 0.00205 },
  ],
  S: [
    { shift: 0, mass: 31.9720711744, abundance: 0.95 },
    { shift: 1, mass: 32.9714589098, abundance: 0.0075 },
    { shift: 2, mass: 33.967867004, abundance: 0.0425 },
  ],
  P: [{ shift: 0, mass: 30.97376199842, abundance: 1.0 }],
  F: [{ shift: 0, mass: 18.99840316273, abundance: 1.0 }],
  Cl: [
    { shift: 0, mass: 34.968852682, abundance: 0.7576 },
    { shift: 2, mass: 36.965902602, abundance: 0.2424 },
  ],
  Br: [
    { shift: 0, mass: 78.9183376, abundance: 0.5069 },
    { shift: 2, mass: 80.9162897, abundance: 0.4931 },
  ],
  I: [{ shift: 0, mass: 126.9044719, abundance: 1.0 }],
  Si: [
    { shift: 0, mass: 27.97692653465, abundance: 0.92223 },
    { shift: 1, mass: 28.9764946649, abundance: 0.04685 },
    { shift: 2, mass: 29.973770136, abundance: 0.03092 },
  ],
  B: [
    { shift: 0, mass: 10.01293695, abundance: 0.199 },
    { shift: 1, mass: 11.00930536, abundance: 0.801 },
  ],
  Na: [{ shift: 0, mass: 22.989769282, abundance: 1.0 }],
  K: [
    { shift: 0, mass: 38.9637064864, abundance: 0.932581 },
    { shift: 1, mass: 39.963998166, abundance: 0.000117 },
    { shift: 2, mass: 40.9618252579, abundance: 0.067302 },
  ],
  Pt: [
    { shift: 0, mass: 191.961038, abundance: 0.00782 },
    { shift: 2, mass: 193.9626803, abundance: 0.32864 },
    { shift: 3, mass: 194.9647911, abundance: 0.33775 },
    { shift: 4, mass: 195.9649515, abundance: 0.25211 },
    { shift: 6, mass: 197.967893, abundance: 0.07368 },
  ],
  Se: [
    { shift: 0, mass: 73.922475934, abundance: 0.0086 },
    { shift: 2, mass: 75.919213704, abundance: 0.0923 },
    { shift: 3, mass: 76.919914154, abundance: 0.076 },
    { shift: 4, mass: 77.91730928, abundance: 0.2369 },
    { shift: 6, mass: 79.9165218, abundance: 0.498 },
    { shift: 8, mass: 81.9166995, abundance: 0.0882 },
  ],
  D: [{ shift: 0, mass: 2.01410177812, abundance: 1.0 }],
  "[13C]": [{ shift: 0, mass: 13.00335483507, abundance: 1.0 }],
  "[15N]": [{ shift: 0, mass: 15.00010889888, abundance: 1.0 }],
};

const MONO_SHIFT_FROM_LIGHTEST: Readonly<Record<ElementSymbol, number>> = {
  C: 0,
  H: 0,
  N: 0,
  O: 0,
  S: 0,
  P: 0,
  F: 0,
  Cl: 0,
  Br: 0,
  I: 0,
  Si: 0,
  B: 1,
  Na: 0,
  K: 0,
  Pt: 3,
  Se: 6,
  D: 0,
  "[13C]": 0,
  "[15N]": 0,
};

const TWO_CHAR_ELEMENTS: Readonly<Record<string, ElementSymbol>> = {
  Cl: "Cl",
  Br: "Br",
  Si: "Si",
  Na: "Na",
  Pt: "Pt",
  Se: "Se",
};

const ONE_CHAR_ELEMENTS: Readonly<Record<string, ElementSymbol>> = {
  C: "C",
  H: "H",
  N: "N",
  O: "O",
  S: "S",
  P: "P",
  F: "F",
  I: "I",
  B: "B",
  K: "K",
  D: "D",
};

export interface NucleophileCatalogItem {
  readonly id: string;
  readonly rust_site: NucleophileSiteId;
  readonly label: string;
  readonly category: Exclude<NucleophileCategory, "custom">;
  readonly formula: string;
  readonly detail: string;
  readonly sugar_kind?: "deoxyribose" | "ribose" | "depurinated_base";
  readonly base_ion_mz?: number;
  readonly base_ion_label?: string;
}

export interface ElectrophileCatalogItem {
  readonly id: string;
  readonly label: string;
  readonly category: Exclude<ElectrophileCategory, "custom">;
  readonly formula: string;
  readonly default_mechanism: AdductMechanismId;
  readonly leaving_group_sn2?: string;
  readonly leaving_group_acylation?: string;
  readonly leaving_group_crosslink?: string;
  readonly diagnostic_ion_mz?: number;
  readonly diagnostic_ion_label?: string;
  readonly detail: string;
}

export interface AdductMechanismOption {
  readonly id: AdductMechanismId;
  readonly label: string;
  readonly default_loss_formula: string;
  readonly note: string;
}

export const ADDUCT_NUCLEOPHILES: readonly NucleophileCatalogItem[] = [
  // Protein / Peptide (8)
  {
    id: "CysSh",
    rust_site: "CysSh",
    label: "Cys-SH",
    category: "protein_peptide",
    formula: "C3H7NO2S",
    detail: "L-Cysteine thiol",
  },
  {
    id: "Glutathione",
    rust_site: "Glutathione",
    label: "Glutathione (GSH)",
    category: "protein_peptide",
    formula: "C10H17N3O6S",
    detail: "gamma-Glu-Cys-Gly trapping tripeptide",
  },
  {
    id: "LysNh2",
    rust_site: "LysNh2",
    label: "Lys-ε-NH2",
    category: "protein_peptide",
    formula: "C6H14N2O2",
    detail: "L-Lysine epsilon-amine",
  },
  {
    id: "HisN",
    rust_site: "HisN",
    label: "His-N",
    category: "protein_peptide",
    formula: "C6H9N3O2",
    detail: "L-Histidine imidazole ring",
  },
  {
    id: "ArgGuanidino",
    rust_site: "ArgGuanidino",
    label: "Arg",
    category: "protein_peptide",
    formula: "C6H14N4O2",
    detail: "L-Arginine guanidinium",
  },
  {
    id: "NTermNh2",
    rust_site: "NTermNh2",
    label: "N-term (Hb-Val)",
    category: "protein_peptide",
    formula: "C5H11NO2",
    detail: "N-terminal alpha-amine modeled as Hb L-valine (C5H11NO2)",
  },
  {
    id: "TyrOh",
    rust_site: "TyrOh",
    label: "Tyr-OH",
    category: "protein_peptide",
    formula: "C9H11NO3",
    detail: "L-Tyrosine phenolic OH / ortho-C",
  },
  {
    id: "SerOh",
    rust_site: "SerOh",
    label: "Ser-OH",
    category: "protein_peptide",
    formula: "C3H7NO3",
    detail: "L-Serine nucleophilic hydroxyl",
  },
  // DNA / RNA (10, including dG_N7_depurinated)
  {
    id: "dG_N2",
    rust_site: "DgN2",
    label: "dG-N2",
    category: "dna_rna",
    formula: "C10H13N5O4",
    detail: "2'-Deoxyguanosine exocyclic N2",
    sugar_kind: "deoxyribose",
    base_ion_mz: 152.0567,
    base_ion_label: "[Gua+H]+",
  },
  {
    id: "dG_N7",
    rust_site: "DgN7",
    label: "dG-N7",
    category: "dna_rna",
    formula: "C10H13N5O4",
    detail: "2'-Deoxyguanosine major-groove N7 (intact)",
    sugar_kind: "deoxyribose",
    base_ion_mz: 152.0567,
    base_ion_label: "[Gua+H]+",
  },
  {
    id: "dG_N7_depurinated",
    rust_site: "DgN7Depurinated",
    label: "Gua-N7 (depurinated)",
    category: "dna_rna",
    formula: "C5H5N5O",
    detail: "Depurinated guanine N7 base released after glycosidic cleavage",
    sugar_kind: "depurinated_base",
    base_ion_mz: 152.0567,
    base_ion_label: "[Gua+H]+",
  },
  {
    id: "dG_O6",
    rust_site: "DgO6",
    label: "dG-O6",
    category: "dna_rna",
    formula: "C10H13N5O4",
    detail: "2'-Deoxyguanosine mutagenic O6",
    sugar_kind: "deoxyribose",
    base_ion_mz: 152.0567,
    base_ion_label: "[Gua+H]+",
  },
  {
    id: "dA_N6",
    rust_site: "DaN6",
    label: "dA-N6",
    category: "dna_rna",
    formula: "C10H13N5O3",
    detail: "2'-Deoxyadenosine exocyclic N6",
    sugar_kind: "deoxyribose",
    base_ion_mz: 136.0618,
    base_ion_label: "[Ade+H]+",
  },
  {
    id: "dC_N4",
    rust_site: "DcN4",
    label: "dC-N4",
    category: "dna_rna",
    formula: "C9H13N3O4",
    detail: "2'-Deoxycytidine exocyclic N4",
    sugar_kind: "deoxyribose",
    base_ion_mz: 112.0505,
    base_ion_label: "[Cyt+H]+",
  },
  {
    id: "dT_O4",
    rust_site: "DtO4",
    label: "dT-O4",
    category: "dna_rna",
    formula: "C10H14N2O5",
    detail: "Thymidine O4 carbonyl",
    sugar_kind: "deoxyribose",
    base_ion_mz: 127.0502,
    base_ion_label: "[Thy+H]+",
  },
  {
    id: "rG_N7",
    rust_site: "RgN7",
    label: "rG-N7",
    category: "dna_rna",
    formula: "C10H13N5O5",
    detail: "Guanosine RNA N7",
    sugar_kind: "ribose",
    base_ion_mz: 152.0567,
    base_ion_label: "[Gua+H]+",
  },
  {
    id: "rA_N6",
    rust_site: "RaN6",
    label: "rA-N6",
    category: "dna_rna",
    formula: "C10H13N5O4",
    detail: "Adenosine RNA N6",
    sugar_kind: "ribose",
    base_ion_mz: 136.0618,
    base_ion_label: "[Ade+H]+",
  },
  {
    id: "rC_N4",
    rust_site: "RcN4",
    label: "rC-N4",
    category: "dna_rna",
    formula: "C9H13N3O5",
    detail: "Cytidine RNA N4",
    sugar_kind: "ribose",
    base_ion_mz: 112.0505,
    base_ion_label: "[Cyt+H]+",
  },
];

export const ADDUCT_ELECTROPHILES: readonly ElectrophileCatalogItem[] = [
  // Oxidative Stress (8)
  {
    id: "acrolein",
    label: "Acrolein",
    category: "oxidative_stress",
    formula: "C3H4O",
    default_mechanism: "michael_addition",
    detail: "alpha,beta-Unsaturated lipid peroxidation aldehyde",
  },
  {
    id: "4-hne",
    label: "4-HNE",
    category: "oxidative_stress",
    formula: "C9H16O2",
    default_mechanism: "michael_addition",
    diagnostic_ion_mz: 139.1117,
    diagnostic_ion_label: "[4-HNE-H2O+H]+",
    detail: "4-Hydroxynonenal lipid peroxidation electrophile",
  },
  {
    id: "mda",
    label: "MDA",
    category: "oxidative_stress",
    formula: "C3H4O2",
    default_mechanism: "schiff_base",
    leaving_group_crosslink: "H4O2",
    detail: "Malondialdehyde (M1dG / enamine-imine adducts)",
  },
  {
    id: "glyoxal",
    label: "Glyoxal",
    category: "oxidative_stress",
    formula: "C2H2O2",
    default_mechanism: "schiff_base",
    leaving_group_crosslink: "H4O2",
    detail: "Reactive dicarbonyl (AGE / gdG precursor)",
  },
  {
    id: "methylglyoxal",
    label: "Methylglyoxal",
    category: "oxidative_stress",
    formula: "C3H4O2",
    default_mechanism: "schiff_base",
    leaving_group_crosslink: "H4O2",
    detail: "MG-H1 / CEdG dicarbonyl glycating agent",
  },
  {
    id: "formaldehyde",
    label: "Formaldehyde",
    category: "oxidative_stress",
    formula: "CH2O",
    default_mechanism: "schiff_base",
    detail: "Hydroxymethyl / methylene crosslink precursor",
  },
  {
    id: "acetaldehyde",
    label: "Acetaldehyde",
    category: "oxidative_stress",
    formula: "C2H4O",
    default_mechanism: "schiff_base",
    detail: "Ethanol-derived N2-ethylidene-dG electrophile",
  },
  {
    id: "crotonaldehyde",
    label: "Crotonaldehyde",
    category: "oxidative_stress",
    formula: "C4H6O",
    default_mechanism: "michael_addition",
    detail: "2-Butenal alpha,beta-unsaturated aldehyde (+70.0419 Da)",
  },
  // Microplastics & Polymer Additives (12)
  {
    id: "styrene-oxide",
    label: "Styrene oxide",
    category: "microplastics_additives",
    formula: "C8H8O",
    default_mechanism: "epoxide_ring_opening",
    diagnostic_ion_mz: 121.0648,
    diagnostic_ion_label: "[StyreneOx+H]+",
    detail: "Polystyrene metabolite and reactive epoxide",
  },
  {
    id: "badge",
    label: "BADGE",
    category: "microplastics_additives",
    formula: "C21H24O4",
    default_mechanism: "epoxide_ring_opening",
    diagnostic_ion_mz: 191.1067,
    diagnostic_ion_label: "[BADGE-frag]+",
    detail: "Bisphenol A diglycidyl ether (epoxy resin monomer)",
  },
  {
    id: "bpa-o-quinone",
    label: "BPA-o-quinone",
    category: "microplastics_additives",
    formula: "C15H14O3",
    default_mechanism: "michael_addition",
    diagnostic_ion_mz: 135.0804,
    diagnostic_ion_label: "[Isopropylphenol]+",
    detail: "Oxidized Bisphenol A catechol-o-quinone",
  },
  {
    id: "bhet",
    label: "BHET (PET)",
    category: "microplastics_additives",
    formula: "C12H14O6",
    default_mechanism: "acylation",
    leaving_group_acylation: "C2H6O2",
    diagnostic_ion_mz: 149.0233,
    diagnostic_ion_label: "[Terephthaloyl-OH]+",
    detail: "Bis(2-hydroxyethyl) terephthalate PET oligomer",
  },
  {
    id: "terephthalic-acid",
    label: "Terephthalic acid",
    category: "microplastics_additives",
    formula: "C8H6O4",
    default_mechanism: "acylation",
    leaving_group_acylation: "H2O",
    diagnostic_ion_mz: 149.0233,
    diagnostic_ion_label: "[C8H5O3]+",
    detail: "PET hydrolysis monomer",
  },
  {
    id: "mehp",
    label: "MEHP",
    category: "microplastics_additives",
    formula: "C16H22O4",
    default_mechanism: "acylation",
    leaving_group_acylation: "H2O",
    diagnostic_ion_mz: 149.0233,
    diagnostic_ion_label: "[PhthalicAnhydride+H]+",
    detail: "Mono(2-ethylhexyl) phthalate plasticizer metabolite",
  },
  {
    id: "dbp",
    label: "DBP",
    category: "microplastics_additives",
    formula: "C16H22O4",
    default_mechanism: "acylation",
    leaving_group_acylation: "C4H10O",
    diagnostic_ion_mz: 149.0233,
    diagnostic_ion_label: "[PhthalicAnhydride+H]+",
    detail: "Dibutyl phthalate plasticizer",
  },
  {
    id: "epsilon-caprolactam",
    label: "Epsilon-caprolactam",
    category: "microplastics_additives",
    formula: "C6H11NO",
    default_mechanism: "acylation",
    leaving_group_acylation: "",
    detail: "Nylon-6 ring-opening acylating monomer (+0)",
  },
  {
    id: "acrylamide",
    label: "Acrylamide",
    category: "microplastics_additives",
    formula: "C3H5NO",
    default_mechanism: "michael_addition",
    detail: "Polyacrylamide monomer and Maillard Michael acceptor",
  },
  {
    id: "vinyl-chloride-epoxide",
    label: "Vinyl chloride epoxide",
    category: "microplastics_additives",
    formula: "C2H3ClO",
    default_mechanism: "sn2_alkylation",
    leaving_group_sn2: "HCl",
    detail: "PVC chloroethylene oxide (-HCl, +42.0106 Da 2-oxoethyl adduct)",
  },
  {
    id: "ethylene-oxide",
    label: "Ethylene oxide",
    category: "microplastics_additives",
    formula: "C2H4O",
    default_mechanism: "epoxide_ring_opening",
    detail: "Oxirane sterilant / glycol monomer (+44.0262 Da 2-hydroxyethyl adduct)",
  },
  {
    id: "propylene-oxide",
    label: "Propylene oxide",
    category: "microplastics_additives",
    formula: "C3H6O",
    default_mechanism: "epoxide_ring_opening",
    detail: "Methyloxirane polyether monomer (+58.0419 Da 2-hydroxypropyl adduct)",
  },
  // Probes & Crosslinkers (6)
  {
    id: "bpde",
    label: "BPDE",
    category: "probes_crosslinkers",
    formula: "C20H14O3",
    default_mechanism: "epoxide_ring_opening",
    diagnostic_ion_mz: 303.1016,
    diagnostic_ion_label: "[BPDE+H]+",
    detail: "Benzo[a]pyrene-7,8-dihydrodiol-9,10-epoxide",
  },
  {
    id: "nem",
    label: "NEM",
    category: "probes_crosslinkers",
    formula: "C6H7NO2",
    default_mechanism: "michael_addition",
    detail: "N-Ethylmaleimide cysteine alkylation probe (+125.0477 Da)",
  },
  {
    id: "iam",
    label: "IAM",
    category: "probes_crosslinkers",
    formula: "C2H4INO",
    default_mechanism: "sn2_alkylation",
    leaving_group_sn2: "HI",
    detail: "Iodoacetamide carbamidomethyl probe (-HI, +57.0215 Da)",
  },
  {
    id: "4-vinylpyridine",
    label: "4-Vinylpyridine",
    category: "probes_crosslinkers",
    formula: "C7H7N",
    default_mechanism: "michael_addition",
    diagnostic_ion_mz: 106.0651,
    diagnostic_ion_label: "[4-VP+H]+",
    detail: "S-pyridylethylation cysteine probe (+105.0578 Da)",
  },
  {
    id: "cisplatin",
    label: "Cisplatin [Pt(NH3)2]",
    category: "probes_crosslinkers",
    formula: "H6N2Pt",
    default_mechanism: "crosslink",
    leaving_group_crosslink: "H2",
    detail: "Diammineplatinum(II) intrastrand/thiol chelator (-H2 for Pt(II) oxidation state)",
  },
  {
    id: "chlorambucil",
    label: "Chlorambucil",
    category: "probes_crosslinkers",
    formula: "C14H19Cl2NO2",
    default_mechanism: "sn2_alkylation",
    leaving_group_sn2: "HCl",
    leaving_group_crosslink: "H2Cl2",
    detail: "Bifunctional nitrogen mustard alkylator/crosslinker (-HCl monoadduct)",
  },
];

export const ADDUCT_MECHANISMS: readonly AdductMechanismOption[] = [
  {
    id: "michael_addition",
    label: "Michael Addition",
    default_loss_formula: "",
    note: "1,4-Conjugate addition (net formula Nu + E)",
  },
  {
    id: "epoxide_ring_opening",
    label: "Epoxide Ring Opening",
    default_loss_formula: "",
    note: "Nucleophilic oxirane ring opening (net formula Nu + E)",
  },
  {
    id: "schiff_base",
    label: "Schiff Base (-H2O)",
    default_loss_formula: "H2O",
    note: "Carbonyl imine condensation with loss of H2O (-18.0106 Da)",
  },
  {
    id: "acylation",
    label: "Acylation",
    default_loss_formula: "H2O",
    note: "Amide/ester acylation with leaving group loss",
  },
  {
    id: "sn2_alkylation",
    label: "SN2 Alkylation",
    default_loss_formula: "",
    note: "Nucleophilic substitution with halide/leaving-group departure",
  },
  {
    id: "crosslink",
    label: "Crosslink",
    default_loss_formula: "",
    note: "Bifunctional chelation or cyclized crosslink",
  },
];

// Exact 1:1 curated screening panels matching crates/spectra-io/src/adductome.rs (19 / 20 / 18 / 14)
export const CURATED_PANELS: readonly {
  readonly id: AdductPanelId;
  readonly label: string;
  readonly subtitle: string;
  readonly pairs: readonly {
    readonly nucleophileId: string;
    readonly electrophileId: string;
    readonly mechanism?: AdductMechanismId;
    readonly leavingGroup?: string;
  }[];
}[] = [
  {
    id: "dna_adductome",
    label: "DNA Adductome Panel",
    subtitle: "Intact 2'-deoxynucleoside & depurinating Gua-N7 adducts (-116.0473 Da dR)",
    pairs: [
      { nucleophileId: "dG_N2", electrophileId: "acrolein" },
      { nucleophileId: "dG_N2", electrophileId: "4-hne" },
      { nucleophileId: "dG_N2", electrophileId: "crotonaldehyde" },
      { nucleophileId: "dG_N2", electrophileId: "acetaldehyde" },
      { nucleophileId: "dG_N2", electrophileId: "bpde" },
      // Canonical cyclized M1dG (-2 H2O, C13H13N5O4, +36.0000 Da).
      {
        nucleophileId: "dG_N2",
        electrophileId: "mda",
        mechanism: "crosslink",
        leavingGroup: "H4O2",
      },
      // Canonical N2-(1-carboxyethyl)-dG (CEdG, +C3H4O2, +72.0211 Da).
      {
        nucleophileId: "dG_N2",
        electrophileId: "methylglyoxal",
        mechanism: "michael_addition",
      },
      { nucleophileId: "dG_N7", electrophileId: "styrene-oxide" },
      { nucleophileId: "dG_N7_depurinated", electrophileId: "styrene-oxide" },
      { nucleophileId: "dG_N7", electrophileId: "ethylene-oxide" },
      { nucleophileId: "dG_N7_depurinated", electrophileId: "ethylene-oxide" },
      { nucleophileId: "dG_O6", electrophileId: "ethylene-oxide" },
      { nucleophileId: "dG_N7", electrophileId: "propylene-oxide" },
      { nucleophileId: "dG_N7", electrophileId: "vinyl-chloride-epoxide" },
      { nucleophileId: "dG_N7", electrophileId: "cisplatin" },
      { nucleophileId: "dG_N7", electrophileId: "chlorambucil" },
      { nucleophileId: "dA_N6", electrophileId: "formaldehyde" },
      { nucleophileId: "dA_N6", electrophileId: "styrene-oxide" },
      { nucleophileId: "dC_N4", electrophileId: "acrolein" },
    ],
  },
  {
    id: "microplastic_polymer_additives",
    label: "Microplastic & Polymer Additives",
    subtitle: "BADGE, BPA-o-quinone, PET/BHET, phthalates, styrene oxide, PVC, EO/PO",
    pairs: [
      { nucleophileId: "dG_N7", electrophileId: "styrene-oxide" },
      { nucleophileId: "Glutathione", electrophileId: "styrene-oxide" },
      { nucleophileId: "NTermNh2", electrophileId: "styrene-oxide" },
      { nucleophileId: "CysSh", electrophileId: "badge" },
      { nucleophileId: "Glutathione", electrophileId: "badge" },
      { nucleophileId: "dG_N2", electrophileId: "badge" },
      { nucleophileId: "Glutathione", electrophileId: "bpa-o-quinone" },
      { nucleophileId: "dG_N7", electrophileId: "bpa-o-quinone" },
      { nucleophileId: "LysNh2", electrophileId: "bhet" },
      { nucleophileId: "LysNh2", electrophileId: "terephthalic-acid" },
      { nucleophileId: "LysNh2", electrophileId: "mehp" },
      { nucleophileId: "LysNh2", electrophileId: "dbp" },
      { nucleophileId: "LysNh2", electrophileId: "epsilon-caprolactam" },
      { nucleophileId: "CysSh", electrophileId: "acrylamide" },
      { nucleophileId: "Glutathione", electrophileId: "acrylamide" },
      { nucleophileId: "NTermNh2", electrophileId: "acrylamide" },
      { nucleophileId: "dG_N7", electrophileId: "vinyl-chloride-epoxide" },
      { nucleophileId: "dG_N7", electrophileId: "ethylene-oxide" },
      { nucleophileId: "NTermNh2", electrophileId: "ethylene-oxide" },
      { nucleophileId: "dG_N7", electrophileId: "propylene-oxide" },
    ],
  },
  {
    id: "oxidative_lipid_stress",
    label: "Oxidative Lipid Stress",
    subtitle: "4-HNE, acrolein, crotonaldehyde, MDA, glyoxal, methylglyoxal",
    pairs: [
      { nucleophileId: "Glutathione", electrophileId: "acrolein" },
      { nucleophileId: "dG_N2", electrophileId: "acrolein" },
      { nucleophileId: "LysNh2", electrophileId: "acrolein" },
      { nucleophileId: "Glutathione", electrophileId: "4-hne" },
      { nucleophileId: "CysSh", electrophileId: "4-hne" },
      { nucleophileId: "HisN", electrophileId: "4-hne" },
      { nucleophileId: "dG_N2", electrophileId: "4-hne" },
      { nucleophileId: "LysNh2", electrophileId: "mda" },
      // Canonical cyclized M1dG (-2 H2O, C13H13N5O4, +36.0000 Da).
      {
        nucleophileId: "dG_N2",
        electrophileId: "mda",
        mechanism: "crosslink",
        leavingGroup: "H4O2",
      },
      { nucleophileId: "ArgGuanidino", electrophileId: "glyoxal" },
      { nucleophileId: "LysNh2", electrophileId: "glyoxal" },
      { nucleophileId: "ArgGuanidino", electrophileId: "methylglyoxal" },
      // Canonical N2-(1-carboxyethyl)-dG (CEdG, +C3H4O2, +72.0211 Da).
      {
        nucleophileId: "dG_N2",
        electrophileId: "methylglyoxal",
        mechanism: "michael_addition",
      },
      { nucleophileId: "LysNh2", electrophileId: "formaldehyde" },
      { nucleophileId: "dA_N6", electrophileId: "formaldehyde" },
      { nucleophileId: "dG_N2", electrophileId: "acetaldehyde" },
      { nucleophileId: "Glutathione", electrophileId: "crotonaldehyde" },
      { nucleophileId: "dG_N2", electrophileId: "crotonaldehyde" },
    ],
  },
  {
    id: "protein_cysteine_probes",
    label: "Protein Cysteine Probes",
    subtitle: "IAM, NEM, 4-Vinylpyridine, acrylamide, 4-HNE, BADGE, acrolein on Cys/GSH",
    pairs: [
      { nucleophileId: "CysSh", electrophileId: "iam" },
      { nucleophileId: "Glutathione", electrophileId: "iam" },
      { nucleophileId: "CysSh", electrophileId: "nem" },
      { nucleophileId: "Glutathione", electrophileId: "nem" },
      { nucleophileId: "CysSh", electrophileId: "4-vinylpyridine" },
      { nucleophileId: "Glutathione", electrophileId: "4-vinylpyridine" },
      { nucleophileId: "CysSh", electrophileId: "acrylamide" },
      { nucleophileId: "Glutathione", electrophileId: "acrylamide" },
      { nucleophileId: "CysSh", electrophileId: "4-hne" },
      { nucleophileId: "Glutathione", electrophileId: "4-hne" },
      { nucleophileId: "CysSh", electrophileId: "badge" },
      { nucleophileId: "Glutathione", electrophileId: "badge" },
      { nucleophileId: "CysSh", electrophileId: "acrolein" },
      { nucleophileId: "Glutathione", electrophileId: "acrolein" },
    ],
  },
];

// ---------------------------------------------------------------------------------------------
// Formula Parser, Mass Calculator, Exact Isotope Convolution & Diagnostic MS/MS Rules
// ---------------------------------------------------------------------------------------------

type ElementMap = Partial<Record<ElementSymbol, number>>;

function totalAtoms(counts: ElementMap): number {
  let sum = 0;
  for (const val of Object.values(counts)) {
    if (typeof val === "number") sum += val;
  }
  return sum;
}

function addCountChecked(
  counts: ElementMap,
  el: ElementSymbol,
  delta: number,
): string | null {
  if (!Number.isInteger(delta) || delta <= 0) {
    return "Atom counts must be positive integers.";
  }
  const nextTotal = totalAtoms(counts) + delta;
  if (nextTotal > MAX_TOTAL_ATOMS) {
    return `Total atom count ${nextTotal} exceeds maximum ${MAX_TOTAL_ATOMS}.`;
  }
  counts[el] = (counts[el] ?? 0) + delta;
  return null;
}

/**
 * Mirrors `adductome.rs::parse_formula`: supports all 19 elements/isotopes (`Se`, `D`, `[2H]`,
 * `[13C]`, `[15N]`, leading `2H`/`13C`/`15N`), nested parentheses (`Pt(NH3)2Cl2`), and enforces
 * `MAX_FORMULA_LEN` (256), `MAX_FORMULA_DEPTH` (8), `MAX_TOTAL_ATOMS` (50,000), and positive counts.
 */
export function parseFormula(
  raw: string,
): { readonly ok: true; readonly counts: ElementMap } | { readonly ok: false; readonly error: string } {
  if (raw.length > MAX_FORMULA_LEN) {
    return { ok: false, error: `Formula length ${raw.length} exceeds maximum ${MAX_FORMULA_LEN}.` };
  }
  const trimmed = raw.trim();
  if (!trimmed) return { ok: false, error: "Formula cannot be empty." };

  let pos = 0;

  const skipWs = (): void => {
    while (pos < trimmed.length && /\s/.test(trimmed[pos]!)) pos += 1;
  };

  const parseStrictPositive = (digits: string): { ok: true; val: number } | { ok: false; error: string } => {
    if (!/^\d+$/.test(digits)) return { ok: false, error: `Invalid atom count "${digits}".` };
    const val = Number.parseInt(digits, 10);
    if (!Number.isSafeInteger(val) || val <= 0) {
      return { ok: false, error: "Zero atom count is not permitted." };
    }
    if (val > MAX_TOTAL_ATOMS) {
      return { ok: false, error: `Atom count ${val} exceeds maximum ${MAX_TOTAL_ATOMS}.` };
    }
    return { ok: true, val };
  };

  const parseOptionalPositive = (): { ok: true; val: number } | { ok: false; error: string } => {
    const start = pos;
    while (pos < trimmed.length && trimmed[pos]! >= "0" && trimmed[pos]! <= "9") pos += 1;
    if (pos === start) return { ok: true, val: 1 };
    return parseStrictPositive(trimmed.slice(start, pos));
  };

  const parseGroup = (
    depth: number,
    expectCloseParen: boolean,
  ): { ok: true; counts: ElementMap } | { ok: false; error: string } => {
    if (depth > MAX_FORMULA_DEPTH) {
      return { ok: false, error: `Parenthesis nesting depth exceeds maximum ${MAX_FORMULA_DEPTH}.` };
    }
    const acc: ElementMap = {};
    let parsedAny = false;

    while (pos < trimmed.length) {
      skipWs();
      if (pos >= trimmed.length) break;
      const ch = trimmed[pos]!;

      if (ch === ")") {
        if (!expectCloseParen) return { ok: false, error: `Unmatched ")" at position ${pos}.` };
        if (!parsedAny) return { ok: false, error: 'Empty parenthesized group "()".' };
        pos += 1;
        return { ok: true, counts: acc };
      }

      if (ch === "(") {
        pos += 1;
        const sub = parseGroup(depth + 1, true);
        if (!sub.ok) return sub;
        const mult = parseOptionalPositive();
        if (!mult.ok) return mult;
        for (const [el, cnt] of Object.entries(sub.counts) as [ElementSymbol, number][]) {
          const scaled = cnt * mult.val;
          if (!Number.isSafeInteger(scaled) || scaled > MAX_TOTAL_ATOMS) {
            return { ok: false, error: `Atom count overflow inside parenthesized group.` };
          }
          const err = addCountChecked(acc, el, scaled);
          if (err) return { ok: false, error: err };
        }
        parsedAny = true;
        continue;
      }

      if (ch === "[") {
        pos += 1;
        const start = pos;
        while (pos < trimmed.length && trimmed[pos] !== "]") pos += 1;
        if (pos >= trimmed.length) return { ok: false, error: 'Unclosed "[" isotope bracket.' };
        const content = trimmed.slice(start, pos).trim();
        pos += 1;

        let el: ElementSymbol | null = null;
        let tail = "";
        if (content.startsWith("13C")) {
          el = "[13C]";
          tail = content.slice(3);
        } else if (content.startsWith("15N")) {
          el = "[15N]";
          tail = content.slice(3);
        } else if (content.startsWith("2H")) {
          el = "D";
          tail = content.slice(2);
        } else if (content.startsWith("D")) {
          el = "D";
          tail = content.slice(1);
        } else {
          return { ok: false, error: `Unsupported bracketed isotope "[${content}]".` };
        }

        let innerCount = 1;
        if (tail.length > 0) {
          const inner = parseStrictPositive(tail);
          if (!inner.ok) return inner;
          innerCount = inner.val;
        }
        const outer = parseOptionalPositive();
        if (!outer.ok) return outer;
        const total = innerCount * outer.val;
        if (!Number.isSafeInteger(total) || total > MAX_TOTAL_ATOMS) {
          return { ok: false, error: "Isotope count overflow." };
        }
        const err = addCountChecked(acc, el, total);
        if (err) return { ok: false, error: err };
        parsedAny = true;
        continue;
      }

      if (ch >= "0" && ch <= "9") {
        const rest = trimmed.slice(pos);
        let el: ElementSymbol | null = null;
        if (rest.startsWith("13C")) {
          el = "[13C]";
          pos += 3;
        } else if (rest.startsWith("15N")) {
          el = "[15N]";
          pos += 3;
        } else if (rest.startsWith("2H")) {
          el = "D";
          pos += 2;
        } else {
          return {
            ok: false,
            error: `Unexpected digit at position ${pos} (only 2H, 13C, 15N isotope prefixes are supported).`,
          };
        }
        const cnt = parseOptionalPositive();
        if (!cnt.ok) return cnt;
        const err = addCountChecked(acc, el, cnt.val);
        if (err) return { ok: false, error: err };
        parsedAny = true;
        continue;
      }

      if (ch >= "A" && ch <= "Z") {
        let el: ElementSymbol | undefined;
        if (pos + 1 < trimmed.length && trimmed[pos + 1]! >= "a" && trimmed[pos + 1]! <= "z") {
          const two = trimmed.slice(pos, pos + 2);
          el = TWO_CHAR_ELEMENTS[two];
          if (!el) return { ok: false, error: `Unsupported element symbol "${two}".` };
          pos += 2;
        } else {
          el = ONE_CHAR_ELEMENTS[ch];
          if (!el) return { ok: false, error: `Unsupported element symbol "${ch}".` };
          pos += 1;
        }
        const cnt = parseOptionalPositive();
        if (!cnt.ok) return cnt;
        const err = addCountChecked(acc, el, cnt.val);
        if (err) return { ok: false, error: err };
        parsedAny = true;
        continue;
      }

      return { ok: false, error: `Unexpected character "${ch}" at position ${pos}.` };
    }

    if (expectCloseParen) return { ok: false, error: 'Unclosed "(" in formula.' };
    return { ok: true, counts: acc };
  };

  const result = parseGroup(0, false);
  if (!result.ok) return result;
  if (pos !== trimmed.length) {
    return { ok: false, error: `Unexpected trailing characters in "${trimmed}".` };
  }
  if (Object.keys(result.counts).length === 0) {
    return { ok: false, error: `Formula "${trimmed}" contains no elements.` };
  }
  return result;
}

function combineElementMaps(
  a: ElementMap,
  b: ElementMap,
  subtract?: ElementMap,
): { readonly ok: true; readonly counts: ElementMap } | { readonly ok: false; readonly error: string } {
  const out: ElementMap = { ...a };
  for (const [el, n] of Object.entries(b) as [ElementSymbol, number][]) {
    const err = addCountChecked(out, el, n);
    if (err) return { ok: false, error: err };
  }
  if (subtract) {
    for (const [el, n] of Object.entries(subtract) as [ElementSymbol, number][]) {
      const next = (out[el] ?? 0) - n;
      if (next < 0) {
        return {
          ok: false,
          error: `Stoichiometry deficit: mechanism loss requires ${n} ${el} atom(s) not present in reactants.`,
        };
      }
      if (next === 0) {
        delete out[el];
      } else {
        out[el] = next;
      }
    }
  }
  return { ok: true, counts: out };
}

function hillAlphaKey(el: ElementSymbol): string {
  if (el === "[13C]") return "C~13";
  if (el === "[15N]") return "N~15";
  return el;
}

function formatHill(counts: ElementMap): string {
  const hasCarbon = (counts.C ?? 0) > 0 || (counts["[13C]"] ?? 0) > 0;
  const entries = (Object.entries(counts) as [ElementSymbol, number][]).filter(([, n]) => n > 0);
  const ordered: [ElementSymbol, number][] = [];
  if (hasCarbon) {
    for (const el of ["C", "[13C]", "H", "D"] as const) {
      const n = counts[el] ?? 0;
      if (n > 0) ordered.push([el, n]);
    }
    const rest = entries
      .filter(([el]) => el !== "C" && el !== "[13C]" && el !== "H" && el !== "D")
      .sort(([a], [b]) => hillAlphaKey(a).localeCompare(hillAlphaKey(b)));
    ordered.push(...rest);
  } else {
    entries.sort(([a], [b]) => hillAlphaKey(a).localeCompare(hillAlphaKey(b)));
    ordered.push(...entries);
  }
  return ordered.map(([el, n]) => (n === 1 ? el : `${el}${n}`)).join("");
}

function calcMonoisotopicMass(counts: ElementMap): number {
  let mass = 0;
  for (const [el, n] of Object.entries(counts) as [ElementSymbol, number][]) {
    mass += MONO_MASS[el] * n;
  }
  return mass;
}

function calcAverageMw(counts: ElementMap): number {
  let mw = 0;
  for (const [el, n] of Object.entries(counts) as [ElementSymbol, number][]) {
    mw += AVG_ATOMIC_WEIGHT[el] * n;
  }
  return mw;
}

type DistBin = [prob: number, weightedDeltaMass: number];

function convolveDist(a: readonly DistBin[], b: readonly DistBin[], nBins: number): DistBin[] {
  const out: DistBin[] = Array.from({ length: nBins }, () => [0, 0]);
  for (let i = 0; i < nBins; i += 1) {
    const pa = a[i]![0];
    if (pa === 0) continue;
    const wa = a[i]![1];
    const limit = nBins - i;
    for (let j = 0; j < limit; j += 1) {
      const pb = b[j]![0];
      if (pb === 0) continue;
      const wb = b[j]![1];
      const bin = out[i + j]!;
      bin[0] += pa * pb;
      bin[1] += wa * pb + pa * wb;
    }
  }
  return out;
}

function powerDist(base: readonly DistBin[], count: number, nBins: number): DistBin[] {
  let result: DistBin[] = Array.from({ length: nBins }, () => [0, 0]);
  result[0] = [1, 0];
  let cur: DistBin[] = base.map(([p, w]) => [p, w]);
  let exp = Math.max(0, Math.floor(count)) >>> 0;
  while (exp > 0) {
    if ((exp & 1) === 1) {
      result = convolveDist(result, cur, nBins);
    }
    exp >>>= 1;
    if (exp > 0) {
      cur = convolveDist(cur, cur, nBins);
    }
  }
  return result;
}

function computeIsotopeEnvelope(
  counts: ElementMap,
  maxOffset = MAX_ISOTOPE_OFFSET,
): AdductIsotopePeakDto[] {
  // Model [M+H]+ ion composition matching adductome.rs::simulate_isotope_envelope
  const ionCounts: ElementMap = { ...counts, H: (counts.H ?? 0) + 1 };

  let monoK = 0;
  let lightestNeutralMass = 0;
  for (const [el, cnt] of Object.entries(counts) as [ElementSymbol, number][]) {
    if (cnt <= 0) continue;
    lightestNeutralMass += cnt * ELEMENT_ISOTOPES[el][0]!.mass;
    monoK += cnt * MONO_SHIFT_FROM_LIGHTEST[el];
  }
  const lightestIonMass = lightestNeutralMass + PROTON_MASS;
  const maxK = Math.min(monoK + Math.min(maxOffset, MAX_ISOTOPE_OFFSET), MAX_CONVOLUTION_BINS - 1);
  const nBins = maxK + 1;

  let dist: DistBin[] = Array.from({ length: nBins }, () => [0, 0]);
  dist[0] = [1, 0];

  for (const [el, cnt] of Object.entries(ionCounts) as [ElementSymbol, number][]) {
    if (cnt <= 0) continue;
    const isos = ELEMENT_ISOTOPES[el];
    if (isos.length <= 1) continue;
    const baseMass = isos[0]!.mass;
    const single: DistBin[] = Array.from({ length: nBins }, () => [0, 0]);
    for (const iso of isos) {
      if (iso.shift < nBins) {
        const dm = iso.mass - baseMass;
        single[iso.shift]![0] += iso.abundance;
        single[iso.shift]![1] += iso.abundance * dm;
      }
    }
    const elemDist = powerDist(single, cnt, nBins);
    dist = convolveDist(dist, elemDist, nBins);
  }

  let maxProb = 0;
  for (const [p] of dist) {
    if (Number.isFinite(p) && p > maxProb) maxProb = p;
  }
  if (maxProb <= 0) return [];

  const peaks: AdductIsotopePeakDto[] = [];
  for (let k = 0; k < dist.length; k += 1) {
    const [p, wDm] = dist[k]!;
    if (!Number.isFinite(p) || p <= 0) continue;
    const rel = (p / maxProb) * 100;
    const isMono = k === monoK;
    if (rel < MIN_ISOTOPE_RELATIVE_INTENSITY && !isMono) continue;
    const nominalOffset = k - monoK;
    const offsetLabel =
      nominalOffset === 0 ? "M" : nominalOffset > 0 ? `M+${nominalOffset}` : `M${nominalOffset}`;
    const mz = lightestIonMass + wDm / p;
    peaks.push({
      nominal_offset: nominalOffset,
      offset_label: offsetLabel,
      mz,
      relative_intensity: rel,
      probability: p,
    });
  }

  // Keep up to 9 strongest / contiguous peaks around M for clean bar-chart display.
  return peaks.slice(0, 9);
}

function buildDiagnosticFragments(
  nuc: NucleophileCatalogItem | null,
  elec: ElectrophileCatalogItem | null,
  adductMass: number,
  deltaMass: number,
): AdductDiagnosticFragmentDto[] {
  const frags: AdductDiagnosticFragmentDto[] = [];
  const mPlusH = adductMass + PROTON_MASS;

  if (nuc?.sugar_kind === "deoxyribose") {
    const lossDa = 116.047344;
    frags.push({
      label: "2'-Deoxyribose neutral loss",
      kind: "neutral_loss",
      target_da_or_mz: lossDa,
      polarity: "unknown",
      is_signature: true,
      formula_loss_or_ion: "C5H8O3",
      diagnostic_note: "Hallmark constant neutral loss (CNL) for DNA nucleoside adducts",
    });
    frags.push({
      label: "[BH + Adduct]+ aglycone ion",
      kind: "product_ion",
      target_da_or_mz: Math.max(50, mPlusH - lossDa),
      polarity: "positive",
      is_signature: true,
      formula_loss_or_ion: "[M+H-dR]+",
      diagnostic_note: "Protonated modified nucleobase product ion after glycosidic cleavage",
    });
    if (nuc.base_ion_mz && nuc.base_ion_label) {
      frags.push({
        label: `Unmodified nucleobase ${nuc.base_ion_label}`,
        kind: "product_ion",
        target_da_or_mz: nuc.base_ion_mz,
        polarity: "positive",
        is_signature: false,
        formula_loss_or_ion: nuc.base_ion_label,
        diagnostic_note: "Secondary cleavage confirming nucleobase identity",
      });
    }
  } else if (nuc?.sugar_kind === "depurinated_base") {
    if (nuc.base_ion_mz && nuc.base_ion_label) {
      frags.push({
        label: `Depurinated base ${nuc.base_ion_label}`,
        kind: "product_ion",
        target_da_or_mz: nuc.base_ion_mz,
        polarity: "positive",
        is_signature: true,
        formula_loss_or_ion: "C5H5N5O",
        diagnostic_note: "Signature protonated guanine ion from N7-depurinated adduct",
      });
    }
    const baseNeutral = 151.0494097;
    if (adductMass > baseNeutral + 10) {
      frags.push({
        label: "Guanine nucleobase neutral loss",
        kind: "neutral_loss",
        target_da_or_mz: baseNeutral,
        polarity: "unknown",
        is_signature: true,
        formula_loss_or_ion: "C5H5N5O",
        diagnostic_note: "Neutral guanine elimination leaving the electrophile moiety ion",
      });
    }
  } else if (nuc?.sugar_kind === "ribose") {
    const lossDa = 132.042259;
    frags.push({
      label: "Ribose neutral loss",
      kind: "neutral_loss",
      target_da_or_mz: lossDa,
      polarity: "unknown",
      is_signature: true,
      formula_loss_or_ion: "C5H8O4",
      diagnostic_note: "Signature constant neutral loss for RNA nucleoside adducts",
    });
    frags.push({
      label: "[BH + Adduct]+ aglycone ion",
      kind: "product_ion",
      target_da_or_mz: Math.max(50, mPlusH - lossDa),
      polarity: "positive",
      is_signature: true,
      formula_loss_or_ion: "[M+H-Rib]+",
      diagnostic_note: "Modified RNA base fragment after ribose elimination",
    });
  } else if (nuc?.id === "Glutathione") {
    frags.push(
      {
        label: "Pyroglutamic acid neutral loss",
        kind: "neutral_loss",
        target_da_or_mz: 129.042593,
        polarity: "unknown",
        is_signature: true,
        formula_loss_or_ion: "C5H7NO3",
        diagnostic_note: "Gold-standard CNL transition for reactive-metabolite GSH conjugates",
      },
      {
        label: "[M+H-129]+ y2 product ion",
        kind: "product_ion",
        target_da_or_mz: Math.max(50, mPlusH - 129.042593),
        polarity: "positive",
        is_signature: true,
        formula_loss_or_ion: "[M+H-PyroGlu]+",
        diagnostic_note: "Primary MS2 quantifier ion in GSH adductomics",
      },
      {
        label: "Glycine neutral loss",
        kind: "neutral_loss",
        target_da_or_mz: 75.032028,
        polarity: "unknown",
        is_signature: false,
        formula_loss_or_ion: "C2H5NO2",
        diagnostic_note: "C-terminal glycine elimination from GSH backbone",
      },
      {
        label: "Unmodified [GSH+H]+",
        kind: "product_ion",
        target_da_or_mz: 308.091083,
        polarity: "positive",
        is_signature: false,
        formula_loss_or_ion: "C10H17N3O6S",
        diagnostic_note: "Intact glutathione reporter ion after retro-Michael cleavage",
      },
    );
  } else {
    const hcoohLoss = 46.005479;
    frags.push(
      {
        label: "Formic acid neutral loss",
        kind: "neutral_loss",
        target_da_or_mz: hcoohLoss,
        polarity: "unknown",
        is_signature: true,
        formula_loss_or_ion: "CH2O2",
        diagnostic_note: "Alpha-amino acid CO + H2O loss (immonium formation)",
      },
      {
        label: "Modified amino-acid immonium ion",
        kind: "product_ion",
        target_da_or_mz: Math.max(40, mPlusH - hcoohLoss),
        polarity: "positive",
        is_signature: true,
        formula_loss_or_ion: "[M+H-HCOOH]+",
        diagnostic_note: "Modified residue immonium ion confirming site of alkylation",
      },
    );
  }

  if (elec?.diagnostic_ion_mz && elec.diagnostic_ion_label) {
    frags.push({
      label: `${elec.label} reporter fragment`,
      kind: "product_ion",
      target_da_or_mz: elec.diagnostic_ion_mz,
      polarity: "positive",
      is_signature: false,
      formula_loss_or_ion: elec.diagnostic_ion_label,
      diagnostic_note: `Electrophile-specific MS/MS marker for ${elec.label}`,
    });
  } else if (deltaMass >= 20) {
    frags.push({
      label: `${elec?.label ?? "Electrophile"} diagnostic ion`,
      kind: "product_ion",
      target_da_or_mz: deltaMass + PROTON_MASS,
      polarity: "positive",
      is_signature: false,
      formula_loss_or_ion: "[Delta+H]+",
      diagnostic_note: "Protonated electrophile moiety ion [Delta + H]+",
    });
  }

  return frags;
}

function resolveLeavingGroup(
  mechanism: AdductMechanismId,
  elecItem: ElectrophileCatalogItem | null,
  elecCounts: ElementMap,
  explicitLeavingGroup?: string | null,
): string {
  if (explicitLeavingGroup !== undefined && explicitLeavingGroup !== null) {
    return explicitLeavingGroup.trim();
  }
  const mechItem = ADDUCT_MECHANISMS.find((m) => m.id === mechanism) ?? ADDUCT_MECHANISMS[0]!;
  if (mechanism === "sn2_alkylation") {
    return (
      elecItem?.leaving_group_sn2 ??
      (elecCounts.I ? "HI" : elecCounts.Br ? "HBr" : elecCounts.Cl ? "HCl" : "")
    );
  }
  if (mechanism === "acylation") {
    return elecItem?.leaving_group_acylation !== undefined
      ? elecItem.leaving_group_acylation
      : "H2O";
  }
  if (mechanism === "crosslink") {
    return elecItem?.leaving_group_crosslink ?? "";
  }
  return mechItem.default_loss_formula;
}

function buildAdductLocal(req: AdductBuildRequest): AdductBuildResult {
  const nucItem =
    req.nucleophile_id === "custom"
      ? null
      : ADDUCT_NUCLEOPHILES.find((n) => n.id === req.nucleophile_id) ?? null;
  const elecItem =
    req.electrophile_id === "custom"
      ? null
      : ADDUCT_ELECTROPHILES.find((e) => e.id === req.electrophile_id) ?? null;
  const mechItem =
    ADDUCT_MECHANISMS.find((m) => m.id === req.mechanism) ?? ADDUCT_MECHANISMS[0]!;

  const nucFormulaRaw =
    req.nucleophile_id === "custom"
      ? req.custom_nucleophile_formula ?? ""
      : nucItem?.formula ?? "";
  const elecFormulaRaw =
    req.electrophile_id === "custom"
      ? req.custom_electrophile_formula ?? ""
      : elecItem?.formula ?? "";

  const nucParsed = parseFormula(nucFormulaRaw);
  const elecParsed = parseFormula(elecFormulaRaw);

  const nucLabel =
    req.nucleophile_id === "custom"
      ? req.nucleophile_label?.trim() || `Custom(${nucFormulaRaw.trim() || "?"})`
      : nucItem?.label ?? req.nucleophile_id;
  const elecLabel =
    req.electrophile_id === "custom"
      ? req.electrophile_label?.trim() || `Custom(${elecFormulaRaw.trim() || "?"})`
      : elecItem?.label ?? req.electrophile_id;

  const emptyFailure = (error: string): AdductBuildResult => ({
    ok: false,
    adduct_id: `${req.nucleophile_id}+${req.electrophile_id}__${req.mechanism}`,
    display_name: `${elecLabel} + ${nucLabel}`,
    nucleophile_id: req.nucleophile_id,
    nucleophile_label: nucLabel,
    electrophile_id: req.electrophile_id,
    electrophile_label: elecLabel,
    stoichiometry: req.stoichiometry,
    mechanism: req.mechanism,
    mechanism_label: mechItem.label,
    adduct_formula_hill: "",
    delta_mass_da: 0,
    monoisotopic_neutral_mass: 0,
    average_molecular_weight: 0,
    esi_ladder: [],
    isotope_envelope: [],
    diagnostic_fragments: [],
    error,
  });

  if (!nucParsed.ok) return emptyFailure(`Nucleophile formula error: ${nucParsed.error}`);
  if (!elecParsed.ok) return emptyFailure(`Electrophile formula error: ${elecParsed.error}`);

  const lossFormula = resolveLeavingGroup(
    req.mechanism,
    elecItem,
    elecParsed.counts,
    req.leaving_group,
  );
  let lossCounts: ElementMap | undefined;
  if (lossFormula.trim()) {
    const parsedLoss = parseFormula(lossFormula);
    if (!parsedLoss.ok) return emptyFailure(`Leaving group formula error: ${parsedLoss.error}`);
    lossCounts = parsedLoss.counts;
  }

  const combined = combineElementMaps(nucParsed.counts, elecParsed.counts, lossCounts);
  if (!combined.ok) return emptyFailure(combined.error);

  const nucMass = calcMonoisotopicMass(nucParsed.counts);
  const adductMass = calcMonoisotopicMass(combined.counts);
  const avgMw = calcAverageMw(combined.counts);
  const deltaMass = adductMass - nucMass;
  const formulaHill = formatHill(combined.counts);

  // Full 8-state ESI ladder matching EsiChargeState::standard_esi_states() with signed charge (-1 for [M-H]-).
  const esiLadder: AdductEsiIonDto[] = [
    { charge_state: "MH+", adduct_label: "[M+H]+", polarity: "positive", charge: 1, mz: adductMass + PROTON_MASS },
    {
      charge_state: "M2H2+",
      adduct_label: "[M+2H]2+",
      polarity: "positive",
      charge: 2,
      mz: (adductMass + 2 * PROTON_MASS) / 2,
    },
    {
      charge_state: "M3H3+",
      adduct_label: "[M+3H]3+",
      polarity: "positive",
      charge: 3,
      mz: (adductMass + 3 * PROTON_MASS) / 3,
    },
    {
      charge_state: "M4H4+",
      adduct_label: "[M+4H]4+",
      polarity: "positive",
      charge: 4,
      mz: (adductMass + 4 * PROTON_MASS) / 4,
    },
    {
      charge_state: "M5H5+",
      adduct_label: "[M+5H]5+",
      polarity: "positive",
      charge: 5,
      mz: (adductMass + 5 * PROTON_MASS) / 5,
    },
    {
      charge_state: "M6H6+",
      adduct_label: "[M+6H]6+",
      polarity: "positive",
      charge: 6,
      mz: (adductMass + 6 * PROTON_MASS) / 6,
    },
    {
      charge_state: "MNa+",
      adduct_label: "[M+Na]+",
      polarity: "positive",
      charge: 1,
      mz: adductMass + SODIUM_ION_MASS,
    },
  ];
  if ((combined.counts.H ?? 0) > 0) {
    esiLadder.push({
      charge_state: "M-H-",
      adduct_label: "[M-H]-",
      polarity: "negative",
      charge: -1,
      mz: adductMass - PROTON_MASS,
    });
  }

  const isotopeEnvelope = computeIsotopeEnvelope(combined.counts, req.max_isotope_offset);
  const diagnosticFragments = buildDiagnosticFragments(nucItem, elecItem, adductMass, deltaMass);
  const warnings: string[] = [];
  if (combined.counts.Pt) {
    warnings.push(
      "Platinum monoisotopic peak anchored at 195Pt (M); lighter 194Pt appears at M-1 and heavier 196/198Pt at M+1/M+3.",
    );
  }
  if (combined.counts.B) {
    warnings.push("Boron monoisotopic peak anchored at 11B (M); lighter 10B (19.9%) appears at M-1.");
  }

  return {
    ok: true,
    adduct_id: `${req.nucleophile_id}+${req.electrophile_id}__${req.mechanism}`,
    display_name: `${nucLabel} + ${elecLabel}`,
    nucleophile_id: req.nucleophile_id,
    nucleophile_label: nucLabel,
    electrophile_id: req.electrophile_id,
    electrophile_label: elecLabel,
    stoichiometry: req.stoichiometry,
    mechanism: req.mechanism,
    mechanism_label: mechItem.label,
    adduct_formula_hill: formulaHill,
    delta_mass_da: deltaMass,
    monoisotopic_neutral_mass: adductMass,
    average_molecular_weight: avgMw,
    esi_ladder: esiLadder,
    isotope_envelope: isotopeEnvelope,
    diagnostic_fragments: diagnosticFragments,
    warnings: warnings.length > 0 ? warnings : undefined,
  };
}

function buildTargetFromAdduct(
  res: AdductBuildResult,
  sourcePanel: AdductPanelId | "custom",
  leavingGroup?: string | null,
): AdductPanelTargetDto {
  const posIon = res.esi_ladder.find((ion) => ion.charge_state === "MH+");
  const negIon = res.esi_ladder.find((ion) => ion.charge_state === "M-H-");
  return {
    target_id: `${sourcePanel}:${res.adduct_id}`,
    name: res.display_name,
    source_panel: sourcePanel,
    nucleophile_id: res.nucleophile_id,
    nucleophile_label: res.nucleophile_label,
    electrophile_id: res.electrophile_id,
    electrophile_label: res.electrophile_label,
    mechanism: res.mechanism,
    leaving_group: leavingGroup ?? null,
    formula_hill: res.adduct_formula_hill,
    monoisotopic_neutral_mass: res.monoisotopic_neutral_mass,
    target_mz_pos: posIon?.mz ?? res.monoisotopic_neutral_mass + PROTON_MASS,
    target_mz_neg: negIon?.mz ?? null,
    diagnostic_neutral_losses_da: res.diagnostic_fragments
      .filter((f) => f.kind === "neutral_loss")
      .map((f) => f.target_da_or_mz),
    diagnostic_product_ions_mz: res.diagnostic_fragments
      .filter((f) => f.kind === "product_ion")
      .map((f) => f.target_da_or_mz),
    enabled: true,
  };
}

function buildPanelTargets(panelId: AdductPanelId): AdductPanelTargetDto[] {
  const panel = CURATED_PANELS.find((p) => p.id === panelId);
  if (!panel) return [];
  const targets: AdductPanelTargetDto[] = [];
  for (const pair of panel.pairs) {
    const elec = ADDUCT_ELECTROPHILES.find((e) => e.id === pair.electrophileId);
    const mech = pair.mechanism ?? elec?.default_mechanism ?? "michael_addition";
    const lg =
      pair.leavingGroup !== undefined
        ? pair.leavingGroup
        : mech === "sn2_alkylation"
          ? (elec?.leaving_group_sn2 ?? null)
          : mech === "acylation"
            ? (elec?.leaving_group_acylation !== undefined ? elec.leaving_group_acylation : "H2O")
            : mech === "crosslink"
              ? (elec?.leaving_group_crosslink ?? null)
              : mech === "schiff_base"
                ? "H2O"
                : null;
    const built = buildAdductLocal({
      nucleophile_id: pair.nucleophileId,
      electrophile_id: pair.electrophileId,
      mechanism: mech,
      leaving_group: lg,
      stoichiometry: 1,
      max_isotope_offset: MAX_ISOTOPE_OFFSET,
    });
    if (built.ok) {
      targets.push(buildTargetFromAdduct(built, panelId, lg));
    }
  }
  return targets;
}

/**
 * Synthetic preview obeying strict Rust tier definitions:
 * - Tier 1: MS1 pass + isotope_cosine >= minIsoCosine + >= 1 MS2 diagnostic match
 * - Tier 2: MS1 pass + isotope_cosine >= minIsoCosine + ZERO MS2 diagnostic matches
 * - Tier 3: MS1 pass + isotope_cosine < minIsoCosine + ZERO MS2 diagnostic matches
 */
function buildDemoScreeningPreview(
  targets: readonly AdductPanelTargetDto[],
  polarity: AdductPolarity,
  ms1PpmTol: number,
  minIsoCosine: number,
): AdductScreenResult {
  const active = targets.filter((t) => t.enabled);
  const sampleTargets = active.slice(0, Math.min(6, active.length));
  const tiers: readonly AdductConfidenceTier[] = [
    "tier1_confirmed",
    "tier1_confirmed",
    "tier2_putative",
    "tier2_putative",
    "tier3_ms1_only",
    "tier3_ms1_only",
  ];
  const rts = [6.42, 9.18, 11.74, 14.05, 8.21, 16.33];
  const ppmOffsets = [0.42, -0.88, 1.65, -2.14, 3.1, -3.45];
  const intensities = [1.84e6, 9.42e5, 4.15e5, 2.71e5, 1.09e5, 6.84e4];

  const hits: AdductScreenHitDto[] = sampleTargets.map((t, idx) => {
    const theoMz =
      polarity === "positive"
        ? t.target_mz_pos
        : t.target_mz_neg ?? Math.max(50, t.monoisotopic_neutral_mass - PROTON_MASS);
    const chargeLabel = polarity === "positive" ? "[M+H]+" : "[M-H]-";
    const ppm = Math.max(-ms1PpmTol * 0.9, Math.min(ms1PpmTol * 0.9, ppmOffsets[idx] ?? 1.2));
    const obsMz = theoMz * (1 + ppm * 1e-6);
    const tier = tiers[idx] ?? "tier3_ms1_only";

    const diagnostics: MatchedMs2DiagnosticDto[] = [];
    if (tier === "tier1_confirmed") {
      if (t.diagnostic_neutral_losses_da[0]) {
        const loss = t.diagnostic_neutral_losses_da[0];
        diagnostics.push({
          rule_label: `CNL -${loss.toFixed(4)} Da`,
          kind: "neutral_loss",
          is_signature: true,
          expected_da_or_mz: loss,
          observed_da_or_mz: loss + 0.0002,
          error_ppm: 1.4,
        });
      }
      if (t.diagnostic_product_ions_mz[0]) {
        const ion = t.diagnostic_product_ions_mz[0];
        diagnostics.push({
          rule_label: `MS2 m/z ${ion.toFixed(4)}`,
          kind: "product_ion",
          is_signature: true,
          expected_da_or_mz: ion,
          observed_da_or_mz: ion - 0.0003,
          error_ppm: -1.8,
        });
      }
    }

    const cosine =
      tier === "tier3_ms1_only"
        ? Math.max(0.1, Number((minIsoCosine - (idx === 4 ? 0.08 : 0.14)).toFixed(3)))
        : Math.min(0.996, Math.max(minIsoCosine + 0.015, idx < 2 ? 0.985 - idx * 0.01 : 0.935));

    return {
      hit_id: `demo-hit-${idx}-${t.target_id}`,
      target_id: t.target_id,
      adduct_name: t.name,
      adduct_formula_hill: t.formula_hill,
      charge_label: chargeLabel,
      confidence_tier: tier,
      apex_rt_min: rts[idx] ?? 7.5 + idx * 1.4,
      theoretical_mz: theoMz,
      observed_mz: obsMz,
      ms1_error_ppm: ppm,
      isotope_cosine: cosine,
      apex_intensity: intensities[idx] ?? 1e5,
      matched_ms2_diagnostics: diagnostics,
      polarity,
    };
  });

  return {
    ok: true,
    mzml_path: "Demo preview (no .mzML file loaded)",
    polarity,
    candidates_screened: active.length,
    elapsed_ms: 42,
    hits,
    is_demo: true,
    screened_ms1_ppm_tol: ms1PpmTol,
    warnings: [
      "Preview mode: synthetic LC-HRMS/MS hit table generated for workflow inspection. Load a real .mzML run to screen experimental spectra and plot EICs.",
    ],
  };
}

// ---------------------------------------------------------------------------------------------
// Scoped Styles (tokens.css variables + WCAG AA text & SC 1.4.11 >= 3:1 control borders)
// ---------------------------------------------------------------------------------------------

const SCOPED_STYLES = `
.bs-add-backdrop {
  z-index: 54;
  padding-top: 32px;
}

.bs-add-dialog {
  --bs-add-control-border: color-mix(in srgb, var(--ink-muted) 80%, var(--bg-elevated));
  width: 960px;
  max-width: 96vw;
  max-height: 92vh;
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
  outline: none;
}

.bs-add-dialog :is(button, input, select, textarea, [tabindex="0"], [tabindex="-1"]):focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-add-dialog :is(button, input, select, textarea):disabled {
  opacity: 0.55;
  cursor: not-allowed;
}

.bs-add-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
}

.bs-add-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}

.bs-add-title-row {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 8px;
}

.bs-add-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
  color: var(--ink-primary);
}

.bs-add-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.3);
}

.bs-add-sub {
  margin: 0;
  font-size: 11px;
  line-height: 1.4;
  color: var(--ink-muted);
}

.bs-add-tabs {
  display: flex;
  align-items: center;
  gap: 4px;
  padding: 8px 18px 0;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
  overflow-x: auto;
}

.bs-add-tab {
  display: inline-flex;
  align-items: center;
  gap: 7px;
  padding: 8px 13px 9px;
  border: 1px solid transparent;
  border-bottom: none;
  border-radius: 8px 8px 0 0;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 12px;
  font-weight: 600;
  white-space: nowrap;
  cursor: pointer;
}

.bs-add-tab:hover:not(:disabled) {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-add-tab.is-active {
  background: var(--bg-elevated);
  border-color: var(--border-subtle);
  color: var(--accent-ink);
  margin-bottom: -1px;
  padding-bottom: 10px;
}

.bs-add-tab-pill {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 1px 6px;
  border-radius: 999px;
  background: var(--bg-segmented);
  color: var(--ink-secondary);
}

.bs-add-tab.is-active .bs-add-tab-pill {
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-add-body {
  padding: 14px 18px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 13px;
  flex: 1;
  min-height: 0;
}

.bs-add-split {
  display: grid;
  grid-template-columns: minmax(320px, 1.04fr) minmax(340px, 1fr);
  gap: 14px;
  align-items: start;
}

@media (max-width: 780px) {
  .bs-add-split {
    grid-template-columns: 1fr;
  }
}

.bs-add-card {
  display: flex;
  flex-direction: column;
  gap: 10px;
  padding: 12px 13px;
  border-radius: 9px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-add-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-add-section-label {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-add-group-title {
  font-size: 10px;
  font-weight: 650;
  text-transform: uppercase;
  letter-spacing: 0.05em;
  color: var(--ink-muted);
  margin-top: 2px;
}

.bs-add-chip-grid {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
}

.bs-add-chip {
  padding: 4px 8px;
  border-radius: 6px;
  border: 1px solid var(--bs-add-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
  transition: border-color 100ms ease, background 100ms ease, color 100ms ease;
}

.bs-add-chip:hover:not(:disabled) {
  border-color: var(--ink-secondary);
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-add-chip.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  color: var(--accent-ink);
  font-weight: 650;
}

.bs-add-mech-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 6px;
}

@media (max-width: 540px) {
  .bs-add-mech-grid {
    grid-template-columns: 1fr;
  }
}

.bs-add-mech-btn {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 1px;
  padding: 6px 8px;
  border-radius: 7px;
  border: 1px solid var(--bs-add-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  text-align: left;
  cursor: pointer;
}

.bs-add-mech-btn:hover:not(:disabled) {
  border-color: var(--ink-secondary);
  background: var(--bg-hover);
}

.bs-add-mech-btn.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  box-shadow: 0 0 0 1px var(--accent);
}

.bs-add-field {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-add-field label,
.bs-add-field-lbl {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-add-input,
.bs-add-select {
  width: 100%;
  padding: 6px 9px;
  border-radius: 7px;
  border: 1px solid var(--bs-add-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 12px;
  outline: none;
  user-select: text;
}

.bs-add-input:focus,
.bs-add-select:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-add-summary-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 7px;
}

.bs-add-kpi {
  padding: 8px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  display: flex;
  flex-direction: column;
  gap: 2px;
}

.bs-add-kpi-label {
  font-size: 10px;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.05em;
  color: var(--ink-muted);
}

.bs-add-kpi-val {
  font-family: var(--font-mono);
  font-size: 13px;
  font-weight: 700;
  font-variant-numeric: tabular-nums;
  color: var(--ink-primary);
  user-select: text;
}

.bs-add-esi-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 6px;
}

@media (max-width: 580px) {
  .bs-add-summary-grid,
  .bs-add-esi-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

.bs-add-esi-cell {
  display: flex;
  flex-direction: column;
  gap: 1px;
  padding: 6px 8px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  font-variant-numeric: tabular-nums;
  user-select: text;
}

.bs-add-esi-label {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 650;
  color: var(--ink-secondary);
}

.bs-add-esi-mz {
  font-family: var(--font-mono);
  font-size: 11.5px;
  font-weight: 700;
  color: var(--ink-primary);
}

.bs-add-iso-chart {
  display: grid;
  grid-auto-flow: column;
  grid-auto-columns: minmax(0, 1fr);
  gap: 6px;
  align-items: end;
  padding: 10px 10px 8px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  height: 118px;
}

.bs-add-iso-col {
  display: flex;
  flex-direction: column;
  align-items: center;
  justify-content: flex-end;
  gap: 4px;
  height: 100%;
  font-variant-numeric: tabular-nums;
}

.bs-add-iso-pct {
  font-family: var(--font-mono);
  font-size: 9px;
  color: var(--ink-secondary);
}

.bs-add-iso-bar-wrap {
  width: 20px;
  flex: 1;
  display: flex;
  align-items: flex-end;
  justify-content: center;
}

.bs-add-iso-bar {
  width: 100%;
  border-radius: 4px 4px 0 0;
  background: var(--accent);
  min-height: 2px;
  transition: height 160ms ease;
}

.bs-add-iso-lbl {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 650;
  color: var(--ink-primary);
}

.bs-add-table-wrap {
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  overflow: auto;
  max-height: 240px;
  background: var(--bg-elevated);
}

.bs-add-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
  font-variant-numeric: tabular-nums;
}

.bs-add-table th {
  position: sticky;
  top: 0;
  background: var(--bg-chrome);
  color: var(--ink-secondary);
  font-size: 10.5px;
  font-weight: 650;
  text-align: left;
  padding: 7px 9px;
  border-bottom: 1px solid var(--border-subtle);
  white-space: nowrap;
}

.bs-add-table td {
  padding: 6px 9px;
  border-bottom: 1px solid var(--border-subtle);
  color: var(--ink-primary);
  vertical-align: middle;
  user-select: text;
}

.bs-add-table tr:last-child td {
  border-bottom: none;
}

.bs-add-num {
  font-family: var(--font-mono);
  text-align: right;
  white-space: nowrap;
}

.bs-add-pill {
  display: inline-flex;
  align-items: center;
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 650;
  padding: 2px 7px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-segmented);
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-add-pill.is-tier1 {
  border-color: var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 14%, var(--bg-elevated)));
  color: var(--ok);
}

.bs-add-pill.is-tier2 {
  border-color: var(--bs-warn-border, color-mix(in srgb, var(--lint-warning) 42%, var(--border-subtle)));
  background: var(--lint-warning-bg);
  color: var(--bs-warn-ink, color-mix(in srgb, var(--lint-warning) 88%, var(--ink-primary)));
}

.bs-add-pill.is-tier3 {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-add-pill.is-loss {
  border-color: rgba(var(--accent-rgb), 0.34);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-add-panel-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 7px;
}

@media (max-width: 760px) {
  .bs-add-panel-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

.bs-add-panel-btn {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 2px;
  padding: 8px 9px;
  border-radius: 8px;
  border: 1px solid var(--bs-add-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  text-align: left;
  cursor: pointer;
}

.bs-add-panel-btn:hover:not(:disabled) {
  border-color: var(--accent);
  background: var(--bg-hover);
}

.bs-add-params-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 8px;
  align-items: end;
}

@media (max-width: 680px) {
  .bs-add-params-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

.bs-add-polarity {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 4px;
  padding: 2px;
  border-radius: 7px;
  background: var(--bg-segmented);
  border: 1px solid var(--bs-add-control-border, var(--ink-muted));
}

.bs-add-pol-btn {
  padding: 5px 8px;
  border: none;
  border-radius: 5px;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
}

.bs-add-pol-btn.is-active {
  background: var(--bg-elevated);
  color: var(--accent-ink);
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.12);
}

.bs-add-status {
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 14%, var(--bg-elevated)));
  color: var(--ok);
  font-size: 11.5px;
  font-weight: 550;
  user-select: text;
}

.bs-add-status.is-error {
  border-color: var(--bs-err-border, color-mix(in srgb, var(--lint-error) 44%, var(--border-subtle)));
  background: var(--lint-error-bg);
  color: var(--lint-error);
}

.bs-add-status.is-info {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-add-mzml-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 8px;
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  font-size: 11.5px;
}

.bs-add-actions-inline {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 6px;
}

.bs-add-text-btn {
  border: none;
  background: transparent;
  padding: 2px 4px;
  color: var(--info-ink);
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}

.bs-add-text-btn:hover:not(:disabled) {
  text-decoration: underline;
}

.bs-add-text-btn.is-danger {
  color: var(--lint-error);
}

.bs-add-target-chips {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
  max-height: 96px;
  overflow-y: auto;
}

.bs-add-target-tag {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 3px 7px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  font-size: 10.5px;
  color: var(--ink-primary);
}

.bs-add-target-tag input[type="checkbox"] {
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-add-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
  flex-shrink: 0;
  flex-wrap: wrap;
}

.bs-add-footer-right {
  display: inline-flex;
  align-items: center;
  gap: 8px;
  margin-left: auto;
  flex-wrap: wrap;
}

.bs-add-btn-disabled {
  opacity: 0.55;
  cursor: not-allowed;
}
`;

// ---------------------------------------------------------------------------------------------
// Component
// ---------------------------------------------------------------------------------------------

export const AdductomicsModal: React.FC<AdductomicsModalProps> = ({
  open,
  onClose,
  activeMzmlPath,
  hasActiveMzml = false,
  onBuildAdduct,
  onScreenMzml,
  onInsertAdductOnCanvas,
  onPlotAdductEic,
}) => {
  const baseId = useId();
  const titleId = `${baseId}-title`;
  const customNucFormulaId = `${baseId}-custom-nuc-formula`;
  const customNucLabelId = `${baseId}-custom-nuc-label`;
  const customElecFormulaId = `${baseId}-custom-elec-formula`;
  const customElecLabelId = `${baseId}-custom-elec-label`;
  const ms1TolId = `${baseId}-ms1-tol`;
  const ms2TolId = `${baseId}-ms2-tol`;
  const minIsoId = `${baseId}-min-iso`;
  const polarityLabelId = `${baseId}-polarity-label`;

  const [activeTab, setActiveTab] = useState<AdductomicsTabId>("build_adduct");

  // Tab 1 state
  const [nucleophileId, setNucleophileId] = useState<string>("dG_N2");
  const [customNucLabel, setCustomNucLabel] = useState<string>("Custom Nu");
  const [customNucFormula, setCustomNucFormula] = useState<string>("C10H13N5O4");
  const [electrophileId, setElectrophileId] = useState<string>("4-hne");
  const [customElecLabel, setCustomElecLabel] = useState<string>("Custom E");
  const [customElecFormula, setCustomElecFormula] = useState<string>("C8H8O");
  const [mechanism, setMechanism] = useState<AdductMechanismId>("michael_addition");
  const [backendAdductOverride, setBackendAdductOverride] = useState<AdductBuildResult | null>(
    null,
  );
  const [buildStatus, setBuildStatus] = useState<{
    readonly tone: "ok" | "error" | "info";
    readonly text: string;
  } | null>(null);

  // Tab 2 state (defaults aligned 1:1 with adductome.rs: ms1=5.0, ms2=10.0, cosine=0.90)
  const [screeningTargets, setScreeningTargets] = useState<readonly AdductPanelTargetDto[]>(() =>
    buildPanelTargets("dna_adductome"),
  );
  const [ms1TolPpm, setMs1TolPpm] = useState<number>(5.0);
  const [ms2TolPpm, setMs2TolPpm] = useState<number>(10.0);
  const [minIsotopeCosine, setMinIsotopeCosine] = useState<number>(0.9);
  const [polarity, setPolarity] = useState<AdductPolarity>("positive");
  const [tierFilter, setTierFilter] = useState<AdductConfidenceTier | "all">("all");
  const [screenResult, setScreenResult] = useState<AdductScreenResult | null>(null);
  const [screenStatus, setScreenStatus] = useState<{
    readonly tone: "ok" | "error" | "info";
    readonly text: string;
  } | null>(null);

  const [busyTask, setBusyTask] = useState<string | null>(null);
  const isBusy = busyTask !== null;

  const mountedRef = useRef(true);
  const openRef = useRef(open);
  const isBusyRef = useRef(false);
  const sessionSeqRef = useRef(0);
  const actionSeqRef = useRef(0);
  const buildReqSeqRef = useRef(0);
  const wasOpenRef = useRef(false);
  const prevMzmlPathRef = useRef<string | null | undefined>(activeMzmlPath);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  const tabRefs = useRef(new Map<AdductomicsTabId, HTMLButtonElement>());
  const polarityRefs = useRef(new Map<AdductPolarity, HTMLButtonElement>());
  const mechRefs = useRef(new Map<AdductMechanismId, HTMLButtonElement>());
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    openRef.current = open;
  }, [open]);

  useEffect(() => {
    isBusyRef.current = isBusy;
  }, [isBusy]);

  useEffect(() => {
    mountedRef.current = true;
    return () => {
      mountedRef.current = false;
    };
  }, []);

  // Clear stale status banners on reopen; invalidate in-flight async work on close.
  useEffect(() => {
    if (open && !wasOpenRef.current) {
      sessionSeqRef.current += 1;
      setBuildStatus(null);
      setScreenStatus(null);
    } else if (!open && wasOpenRef.current) {
      sessionSeqRef.current += 1;
      actionSeqRef.current += 1;
      buildReqSeqRef.current += 1;
      isBusyRef.current = false;
      setBusyTask(null);
    }
    wasOpenRef.current = open;
  }, [open]);

  // Reset screening results and invalidate in-flight screening runs when activeMzmlPath changes.
  useEffect(() => {
    if (prevMzmlPathRef.current === activeMzmlPath) return;
    prevMzmlPathRef.current = activeMzmlPath;
    sessionSeqRef.current += 1;
    actionSeqRef.current += 1;
    isBusyRef.current = false;
    setBusyTask(null);
    setScreenResult(null);
    setScreenStatus(null);
  }, [activeMzmlPath]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.isComposing) return;
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!isBusyRef.current) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, onClose]);

  const activeElectrophileItem = useMemo(
    () =>
      electrophileId === "custom"
        ? null
        : ADDUCT_ELECTROPHILES.find((e) => e.id === electrophileId) ?? null,
    [electrophileId],
  );

  const inferredLeavingGroup = useMemo<string | null>(() => {
    if (mechanism === "sn2_alkylation") return activeElectrophileItem?.leaving_group_sn2 ?? null;
    if (mechanism === "acylation") {
      return activeElectrophileItem?.leaving_group_acylation !== undefined
        ? activeElectrophileItem.leaving_group_acylation
        : "H2O";
    }
    if (mechanism === "crosslink") {
      return activeElectrophileItem?.leaving_group_crosslink ?? null;
    }
    if (mechanism === "schiff_base") return "H2O";
    return null;
  }, [mechanism, activeElectrophileItem]);

  const buildRequest = useMemo<AdductBuildRequest>(
    () => ({
      nucleophile_id: nucleophileId,
      nucleophile_label: nucleophileId === "custom" ? customNucLabel : null,
      custom_nucleophile_formula: nucleophileId === "custom" ? customNucFormula : null,
      electrophile_id: electrophileId,
      electrophile_label: electrophileId === "custom" ? customElecLabel : null,
      custom_electrophile_formula: electrophileId === "custom" ? customElecFormula : null,
      mechanism,
      leaving_group: inferredLeavingGroup,
      stoichiometry: 1,
      max_isotope_offset: MAX_ISOTOPE_OFFSET,
    }),
    [
      nucleophileId,
      customNucLabel,
      customNucFormula,
      electrophileId,
      customElecLabel,
      customElecFormula,
      mechanism,
      inferredLeavingGroup,
    ],
  );

  // Sync with optional Rust backend callback (debounced for custom typing; errors surfaced honestly).
  useEffect(() => {
    setBackendAdductOverride(null);
    if (!open || !onBuildAdduct) return;
    const isCustomTyping = nucleophileId === "custom" || electrophileId === "custom";
    const delayMs = isCustomTyping ? 150 : 0;
    const reqSeq = ++buildReqSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    let cancelled = false;

    const timer = window.setTimeout(() => {
      void onBuildAdduct(buildRequest)
        .then((res) => {
          if (
            cancelled ||
            !mountedRef.current ||
            !openRef.current ||
            reqSeq !== buildReqSeqRef.current ||
            sessionSeq !== sessionSeqRef.current
          ) {
            return;
          }
          setBackendAdductOverride(res);
          if (!res.ok && res.error) {
            setBuildStatus({ tone: "error", text: res.error });
          } else if (res.ok) {
            setBuildStatus((prev) => (prev?.tone === "error" ? null : prev));
          }
        })
        .catch((err) => {
          if (
            cancelled ||
            !mountedRef.current ||
            !openRef.current ||
            reqSeq !== buildReqSeqRef.current ||
            sessionSeq !== sessionSeqRef.current
          ) {
            return;
          }
          setBuildStatus({
            tone: "error",
            text: `Adduct backend request failed (showing local stoichiometry): ${err instanceof Error ? err.message : String(err)}`,
          });
        });
    }, delayMs);

    return () => {
      cancelled = true;
      window.clearTimeout(timer);
    };
  }, [open, onBuildAdduct, buildRequest, nucleophileId, electrophileId]);

  const localAdduct = useMemo(() => buildAdductLocal(buildRequest), [buildRequest]);
  const activeAdduct = backendAdductOverride ?? localAdduct;

  const proteinNucleophiles = useMemo(
    () => ADDUCT_NUCLEOPHILES.filter((n) => n.category === "protein_peptide"),
    [],
  );
  const dnaRnaNucleophiles = useMemo(
    () => ADDUCT_NUCLEOPHILES.filter((n) => n.category === "dna_rna"),
    [],
  );
  const oxidativeElectrophiles = useMemo(
    () => ADDUCT_ELECTROPHILES.filter((e) => e.category === "oxidative_stress"),
    [],
  );
  const microplasticElectrophiles = useMemo(
    () => ADDUCT_ELECTROPHILES.filter((e) => e.category === "microplastics_additives"),
    [],
  );
  const probeElectrophiles = useMemo(
    () => ADDUCT_ELECTROPHILES.filter((e) => e.category === "probes_crosslinkers"),
    [],
  );

  const handleSelectElectrophile = useCallback((item: ElectrophileCatalogItem) => {
    if (isBusyRef.current) return;
    setElectrophileId(item.id);
    setMechanism(item.default_mechanism);
    setBuildStatus(null);
  }, []);

  const handleInsertOnCanvas = useCallback(async () => {
    if (isBusyRef.current || !activeAdduct.ok || !onInsertAdductOnCanvas) return;

    const actionSeq = ++actionSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      actionSeq === actionSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Inserting adduct onto canvas...");
    setBuildStatus(null);
    try {
      const ok = await onInsertAdductOnCanvas({
        display_name: activeAdduct.display_name,
        formula_hill: activeAdduct.adduct_formula_hill,
        monoisotopic_neutral_mass: activeAdduct.monoisotopic_neutral_mass,
        delta_mass_da: activeAdduct.delta_mass_da,
        smiles: activeAdduct.smiles ?? null,
        mechanism: activeAdduct.mechanism,
      });
      if (!isCurrent()) return;
      if (ok === false) {
        setBuildStatus({
          tone: "error",
          text: "Could not insert adduct onto the active document canvas.",
        });
      } else {
        setBuildStatus({
          tone: "ok",
          text: `Inserted ${activeAdduct.display_name} (${activeAdduct.adduct_formula_hill}) onto canvas.`,
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setBuildStatus({
          tone: "error",
          text: err instanceof Error ? err.message : String(err),
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [activeAdduct, onInsertAdductOnCanvas]);

  const handleAddToScreeningPanel = useCallback(() => {
    if (isBusyRef.current || !activeAdduct.ok) return;
    const target = buildTargetFromAdduct(activeAdduct, "custom", inferredLeavingGroup);
    const alreadyExists = screeningTargets.some((item) => item.target_id === target.target_id);
    if (!alreadyExists && screeningTargets.length >= MAX_SCREEN_CANDIDATES) {
      setBuildStatus({
        tone: "error",
        text: `Screening panel is at the maximum of ${MAX_SCREEN_CANDIDATES} targets. Remove targets in Tab 2 before adding more.`,
      });
      return;
    }
    setScreeningTargets((prev) => {
      if (prev.some((item) => item.target_id === target.target_id)) {
        return prev.map((item) =>
          item.target_id === target.target_id ? { ...target, enabled: true } : item,
        );
      }
      if (prev.length >= MAX_SCREEN_CANDIDATES) {
        return prev;
      }
      return [target, ...prev];
    });
    setBuildStatus({
      tone: "ok",
      text: alreadyExists
        ? `Updated ${target.name} (${target.formula_hill}, [M+H]+ ${target.target_mz_pos.toFixed(4)}) in the Tab 2 screening panel.`
        : `Added ${target.name} (${target.formula_hill}, [M+H]+ ${target.target_mz_pos.toFixed(4)}) to the Tab 2 screening panel.`,
    });
  }, [activeAdduct, inferredLeavingGroup, screeningTargets]);

  const handleLoadPanel = useCallback((panelId: AdductPanelId, mode: "replace" | "append") => {
    if (isBusyRef.current) return;
    const incoming = buildPanelTargets(panelId);
    const panelMeta = CURATED_PANELS.find((p) => p.id === panelId);
    setScreeningTargets((prev) => {
      const next =
        mode === "replace"
          ? [...prev.filter((item) => item.source_panel === "custom"), ...incoming]
          : [
              ...prev,
              ...incoming.filter((t) => !prev.some((existing) => existing.target_id === t.target_id)),
            ];
      return next.slice(0, MAX_SCREEN_CANDIDATES);
    });
    setScreenStatus({
      tone: "info",
      text: `Loaded ${panelMeta?.label ?? panelId} (${incoming.length} targets; custom adducts preserved).`,
    });
  }, []);

  const enabledTargetCount = useMemo(
    () => screeningTargets.filter((t) => t.enabled).length,
    [screeningTargets],
  );

  const handleScreenActiveMzml = useCallback(async () => {
    if (isBusyRef.current || !onScreenMzml || !hasActiveMzml) return;
    const enabledTargets = screeningTargets.filter((t) => t.enabled);
    if (enabledTargets.length === 0) {
      setScreenStatus({
        tone: "error",
        text: "Enable at least one adduct target in the screening panel first.",
      });
      return;
    }
    if (enabledTargets.length > MAX_SCREEN_CANDIDATES) {
      setScreenStatus({
        tone: "error",
        text: `At most ${MAX_SCREEN_CANDIDATES} enabled targets can be screened per batch.`,
      });
      return;
    }

    const req: AdductScreenRequest = {
      mzml_path: activeMzmlPath ?? null,
      polarity,
      ms1_ppm_tol: ms1TolPpm,
      ms2_ppm_tol: ms2TolPpm,
      min_isotope_cosine: minIsotopeCosine,
      targets: enabledTargets,
    };

    const actionSeq = ++actionSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      actionSeq === actionSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Screening active .mzML run...");
    setScreenStatus(null);
    try {
      const res = await onScreenMzml(req);
      if (!isCurrent()) return;
      if (res.ok) {
        setScreenResult({
          ...res,
          is_demo: false,
          screened_ms1_ppm_tol: ms1TolPpm,
        });
        setScreenStatus({
          tone: "ok",
          text: `Screened ${res.candidates_screened} targets in ${polarity} ESI mode: ${res.hits.length} putative/confirmed hit${res.hits.length === 1 ? "" : "s"}${typeof res.elapsed_ms === "number" ? ` (${res.elapsed_ms} ms)` : ""}.`,
        });
      } else {
        setScreenResult(null);
        setScreenStatus({
          tone: "error",
          text: res.error || "LC-HRMS/MS screening failed.",
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setScreenStatus({
          tone: "error",
          text: err instanceof Error ? err.message : String(err),
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [
    screeningTargets,
    activeMzmlPath,
    polarity,
    ms1TolPpm,
    ms2TolPpm,
    minIsotopeCosine,
    onScreenMzml,
    hasActiveMzml,
  ]);

  const handlePreviewDemoScreening = useCallback(() => {
    if (isBusyRef.current) return;
    const preview = buildDemoScreeningPreview(
      screeningTargets,
      polarity,
      ms1TolPpm,
      minIsotopeCosine,
    );
    setScreenResult(preview);
    setScreenStatus({
      tone: "info",
      text: `Showing ${preview.hits.length} synthetic preview hits across Tier 1, Tier 2, and Tier 3 for ${polarity} mode.`,
    });
  }, [screeningTargets, polarity, ms1TolPpm, minIsotopeCosine]);

  const handlePlotEic = useCallback(
    async (hit: AdductScreenHitDto) => {
      if (isBusyRef.current || screenResult?.is_demo || !onPlotAdductEic) return;
      const tolPpm = screenResult?.screened_ms1_ppm_tol ?? ms1TolPpm;
      const payload: AdductEicPlotRequest = {
        hit_id: hit.hit_id,
        adduct_name: hit.adduct_name,
        charge_label: hit.charge_label,
        target_mz: hit.theoretical_mz,
        observed_mz: hit.observed_mz,
        tol_ppm: tolPpm,
        apex_rt_min: hit.apex_rt_min,
        polarity: hit.polarity,
        mzml_path: activeMzmlPath ?? null,
      };

      const actionSeq = ++actionSeqRef.current;
      const sessionSeq = sessionSeqRef.current;
      const isCurrent = (): boolean =>
        mountedRef.current &&
        openRef.current &&
        actionSeq === actionSeqRef.current &&
        sessionSeq === sessionSeqRef.current;

      isBusyRef.current = true;
      setBusyTask(`Plotting EIC for ${hit.adduct_name}...`);
      setScreenStatus(null);
      try {
        const res = await onPlotAdductEic(payload);
        if (!isCurrent()) return;
        if (res === false) {
          setScreenStatus({
            tone: "error",
            text: `Could not plot EIC trace for ${hit.adduct_name}.`,
          });
        } else {
          setScreenStatus({
            tone: "ok",
            text: `Plotted EIC for ${hit.adduct_name} ${hit.charge_label} (m/z ${hit.observed_mz.toFixed(4)}, RT ${hit.apex_rt_min.toFixed(2)} min).`,
          });
        }
      } catch (err) {
        if (isCurrent()) {
          setScreenStatus({
            tone: "error",
            text: err instanceof Error ? err.message : String(err),
          });
        }
      } finally {
        if (isCurrent()) {
          isBusyRef.current = false;
          setBusyTask(null);
        }
      }
    },
    [screenResult, ms1TolPpm, activeMzmlPath, onPlotAdductEic],
  );

  const filteredHits = useMemo(() => {
    if (!screenResult) return [];
    const sorted = [...screenResult.hits].sort((a, b) => {
      const rank = (t: AdductConfidenceTier): number =>
        t === "tier1_confirmed" ? 0 : t === "tier2_putative" ? 1 : 2;
      const diff = rank(a.confidence_tier) - rank(b.confidence_tier);
      if (diff !== 0) return diff;
      return Math.abs(a.ms1_error_ppm) - Math.abs(b.ms1_error_ppm);
    });
    if (tierFilter === "all") return sorted;
    return sorted.filter((h) => h.confidence_tier === tierFilter);
  }, [screenResult, tierFilter]);

  const tierCounts = useMemo(() => {
    const hits = screenResult?.hits ?? [];
    return {
      tier1: hits.filter((h) => h.confidence_tier === "tier1_confirmed").length,
      tier2: hits.filter((h) => h.confidence_tier === "tier2_putative").length,
      tier3: hits.filter((h) => h.confidence_tier === "tier3_ms1_only").length,
    };
  }, [screenResult]);

  const handleTabKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const order: readonly AdductomicsTabId[] = ["build_adduct", "screen_mzml"];
      const idx = order.indexOf(activeTab);
      let nextTab: AdductomicsTabId | null = null;
      if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
        nextTab = order[(idx + 1) % order.length]!;
      } else if (e.key === "Home") {
        nextTab = order[0]!;
      } else if (e.key === "End") {
        nextTab = order[order.length - 1]!;
      }
      if (!nextTab) return;
      e.preventDefault();
      setActiveTab(nextTab);
      tabRefs.current.get(nextTab)?.focus();
    },
    [activeTab],
  );

  const handlePolarityKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const order: readonly AdductPolarity[] = ["positive", "negative"];
      const idx = order.indexOf(polarity);
      let nextPol: AdductPolarity | null = null;
      if (
        e.key === "ArrowRight" ||
        e.key === "ArrowLeft" ||
        e.key === "ArrowUp" ||
        e.key === "ArrowDown"
      ) {
        nextPol = order[(idx + 1) % order.length]!;
      } else if (e.key === "Home") {
        nextPol = order[0]!;
      } else if (e.key === "End") {
        nextPol = order[order.length - 1]!;
      }
      if (!nextPol) return;
      e.preventDefault();
      setPolarity(nextPol);
      polarityRefs.current.get(nextPol)?.focus();
    },
    [polarity],
  );

  const handleMechanismKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const order = ADDUCT_MECHANISMS.map((m) => m.id);
      const idx = order.indexOf(mechanism);
      const last = order.length - 1;
      let nextIdx: number | null = null;
      if (e.key === "ArrowRight" || e.key === "ArrowDown") nextIdx = idx === last ? 0 : idx + 1;
      else if (e.key === "ArrowLeft" || e.key === "ArrowUp") nextIdx = idx === 0 ? last : idx - 1;
      else if (e.key === "Home") nextIdx = 0;
      else if (e.key === "End") nextIdx = last;
      if (nextIdx === null) return;
      e.preventDefault();
      const target = order[nextIdx];
      if (!target) return;
      setMechanism(target);
      setBuildStatus(null);
      mechRefs.current.get(target)?.focus();
    },
    [mechanism],
  );

  const handleChipGroupKeyDown = useCallback(
    <T extends { readonly id: string }>(
      e: React.KeyboardEvent<HTMLDivElement>,
      items: readonly T[],
      currentId: string,
      onSelectItem: (item: T) => void,
    ) => {
      if (isBusyRef.current || items.length === 0) return;
      const idx = items.findIndex((i) => i.id === currentId);
      const cur = idx >= 0 ? idx : 0;
      const last = items.length - 1;
      let nextIdx: number | null = null;
      if (e.key === "ArrowRight" || e.key === "ArrowDown") nextIdx = cur === last ? 0 : cur + 1;
      else if (e.key === "ArrowLeft" || e.key === "ArrowUp") nextIdx = cur === 0 ? last : cur - 1;
      else if (e.key === "Home") nextIdx = 0;
      else if (e.key === "End") nextIdx = last;
      if (nextIdx === null) return;
      e.preventDefault();
      const item = items[nextIdx];
      if (!item) return;
      onSelectItem(item);
      const buttons = e.currentTarget.querySelectorAll<HTMLButtonElement>('[role="radio"]');
      buttons[nextIdx]?.focus();
    },
    [],
  );

  if (!open) return null;

  const tierLabel = (tier: AdductConfidenceTier): string => {
    if (tier === "tier1_confirmed") return "Tier 1 Confirmed";
    if (tier === "tier2_putative") return "Tier 2 Putative";
    return "Tier 3 MS1 Only";
  };

  const tierClass = (tier: AdductConfidenceTier): string => {
    if (tier === "tier1_confirmed") return "is-tier1";
    if (tier === "tier2_putative") return "is-tier2";
    return "is-tier3";
  };

  return (
    <div
      className="palette-backdrop bs-add-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && !isBusyRef.current) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-add-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        aria-busy={isBusy}
        tabIndex={-1}
      >
        <header className="bs-add-head">
          <div className="bs-add-head-left">
            <div className="bs-add-title-row">
              <h2 id={titleId}>LC-HRMS/MS Adductomics Builder &amp; .mzML Screener</h2>
              <span className="bs-add-badge">Exposome / HRMS</span>
            </div>
            <p className="bs-add-sub">
              Build covalent protein, DNA, and RNA adducts with oxidative stress, microplastic, and xenobiotic electrophiles, then screen LC-HRMS/MS .mzML runs.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={isBusy}
            onClick={() => {
              if (!isBusyRef.current) onClose();
            }}
            aria-label="Close Adductomics workbench"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div
          className="bs-add-tabs"
          role="tablist"
          aria-label="Adductomics workbench tabs"
          onKeyDown={handleTabKeyDown}
        >
          <button
            ref={(el) => {
              if (el) tabRefs.current.set("build_adduct", el);
              else tabRefs.current.delete("build_adduct");
            }}
            type="button"
            role="tab"
            id={`${baseId}-tab-build`}
            aria-selected={activeTab === "build_adduct"}
            aria-controls={`${baseId}-panel-build`}
            tabIndex={activeTab === "build_adduct" ? 0 : -1}
            disabled={isBusy}
            className={`bs-add-tab ${activeTab === "build_adduct" ? "is-active" : ""}`}
            onClick={() => setActiveTab("build_adduct")}
          >
            Build Covalent Adduct
          </button>
          <button
            ref={(el) => {
              if (el) tabRefs.current.set("screen_mzml", el);
              else tabRefs.current.delete("screen_mzml");
            }}
            type="button"
            role="tab"
            id={`${baseId}-tab-screen`}
            aria-selected={activeTab === "screen_mzml"}
            aria-controls={`${baseId}-panel-screen`}
            tabIndex={activeTab === "screen_mzml" ? 0 : -1}
            disabled={isBusy}
            className={`bs-add-tab ${activeTab === "screen_mzml" ? "is-active" : ""}`}
            onClick={() => setActiveTab("screen_mzml")}
          >
            Screen .mzML LC-HRMS/MS Run
            <span className="bs-add-tab-pill">{enabledTargetCount} targets</span>
          </button>
        </div>

        <div className="bs-add-body">
          {/* ================================================================= */}
          {/* TAB 1: BUILD COVALENT ADDUCT                                      */}
          {/* ================================================================= */}
          {activeTab === "build_adduct" && (
            <div
              id={`${baseId}-panel-build`}
              role="tabpanel"
              aria-labelledby={`${baseId}-tab-build`}
              className="bs-add-split"
            >
              {/* Left Column: Nucleophile, Electrophile & Mechanism Selectors */}
              <div style={{ display: "flex", flexDirection: "column", gap: "11px" }}>
                <div className="bs-add-card">
                  <div className="bs-add-section-head">
                    <span className="bs-add-section-label">1. Biological Nucleophile</span>
                    <button
                      type="button"
                      disabled={isBusy}
                      className={`bs-add-chip ${nucleophileId === "custom" ? "is-active" : ""}`}
                      onClick={() => {
                        setNucleophileId("custom");
                        setBuildStatus(null);
                      }}
                    >
                      Custom Formula
                    </button>
                  </div>

                  <span className="bs-add-group-title">Protein / Peptide</span>
                  <div
                    className="bs-add-chip-grid"
                    role="radiogroup"
                    aria-label="Protein and peptide nucleophiles"
                    onKeyDown={(e) =>
                      handleChipGroupKeyDown(e, proteinNucleophiles, nucleophileId, (item) => {
                        setNucleophileId(item.id);
                        setBuildStatus(null);
                      })
                    }
                  >
                    {proteinNucleophiles.map((item, idx) => {
                      const active = nucleophileId === item.id;
                      const groupHasActive = proteinNucleophiles.some((p) => p.id === nucleophileId);
                      return (
                        <button
                          key={item.id}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active || (!groupHasActive && idx === 0) ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-chip ${active ? "is-active" : ""}`}
                          title={`${item.detail} (${item.formula})`}
                          onClick={() => {
                            setNucleophileId(item.id);
                            setBuildStatus(null);
                          }}
                        >
                          {item.label}
                        </button>
                      );
                    })}
                  </div>

                  <span className="bs-add-group-title">DNA / RNA</span>
                  <div
                    className="bs-add-chip-grid"
                    role="radiogroup"
                    aria-label="DNA and RNA nucleophiles"
                    onKeyDown={(e) =>
                      handleChipGroupKeyDown(e, dnaRnaNucleophiles, nucleophileId, (item) => {
                        setNucleophileId(item.id);
                        setBuildStatus(null);
                      })
                    }
                  >
                    {dnaRnaNucleophiles.map((item, idx) => {
                      const active = nucleophileId === item.id;
                      const groupHasActive = dnaRnaNucleophiles.some((p) => p.id === nucleophileId);
                      return (
                        <button
                          key={item.id}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active || (!groupHasActive && idx === 0) ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-chip ${active ? "is-active" : ""}`}
                          title={`${item.detail} (${item.formula})`}
                          onClick={() => {
                            setNucleophileId(item.id);
                            setBuildStatus(null);
                          }}
                        >
                          {item.label}
                        </button>
                      );
                    })}
                  </div>

                  {nucleophileId === "custom" && (
                    <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr", gap: "8px" }}>
                      <div className="bs-add-field">
                        <label htmlFor={customNucLabelId}>Custom Label</label>
                        <input
                          id={customNucLabelId}
                          type="text"
                          className="bs-add-input"
                          disabled={isBusy}
                          value={customNucLabel}
                          onChange={(e) => setCustomNucLabel(e.target.value)}
                          placeholder="e.g. Peptide-Cys"
                        />
                      </div>
                      <div className="bs-add-field">
                        <label htmlFor={customNucFormulaId}>Formula (Hill / Parentheses)</label>
                        <input
                          id={customNucFormulaId}
                          type="text"
                          className="bs-add-input mono"
                          disabled={isBusy}
                          value={customNucFormula}
                          onChange={(e) => setCustomNucFormula(e.target.value)}
                          placeholder="C10H17N3O6S"
                        />
                      </div>
                    </div>
                  )}
                </div>

                <div className="bs-add-card">
                  <div className="bs-add-section-head">
                    <span className="bs-add-section-label">2. Electrophile / Xenobiotic / Microplastic</span>
                    <button
                      type="button"
                      disabled={isBusy}
                      className={`bs-add-chip ${electrophileId === "custom" ? "is-active" : ""}`}
                      onClick={() => {
                        setElectrophileId("custom");
                        setBuildStatus(null);
                      }}
                    >
                      Custom Formula
                    </button>
                  </div>

                  <span className="bs-add-group-title">Oxidative Stress</span>
                  <div
                    className="bs-add-chip-grid"
                    role="radiogroup"
                    aria-label="Oxidative stress electrophiles"
                    onKeyDown={(e) =>
                      handleChipGroupKeyDown(
                        e,
                        oxidativeElectrophiles,
                        electrophileId,
                        handleSelectElectrophile,
                      )
                    }
                  >
                    {oxidativeElectrophiles.map((item, idx) => {
                      const active = electrophileId === item.id;
                      const groupHasActive = oxidativeElectrophiles.some((p) => p.id === electrophileId);
                      return (
                        <button
                          key={item.id}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active || (!groupHasActive && idx === 0) ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-chip ${active ? "is-active" : ""}`}
                          title={`${item.detail} (${item.formula})`}
                          onClick={() => handleSelectElectrophile(item)}
                        >
                          {item.label}
                        </button>
                      );
                    })}
                  </div>

                  <span className="bs-add-group-title">Microplastics &amp; Polymer Additives</span>
                  <div
                    className="bs-add-chip-grid"
                    role="radiogroup"
                    aria-label="Microplastic and polymer additive electrophiles"
                    onKeyDown={(e) =>
                      handleChipGroupKeyDown(
                        e,
                        microplasticElectrophiles,
                        electrophileId,
                        handleSelectElectrophile,
                      )
                    }
                  >
                    {microplasticElectrophiles.map((item, idx) => {
                      const active = electrophileId === item.id;
                      const groupHasActive = microplasticElectrophiles.some(
                        (p) => p.id === electrophileId,
                      );
                      return (
                        <button
                          key={item.id}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active || (!groupHasActive && idx === 0) ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-chip ${active ? "is-active" : ""}`}
                          title={`${item.detail} (${item.formula})`}
                          onClick={() => handleSelectElectrophile(item)}
                        >
                          {item.label}
                        </button>
                      );
                    })}
                  </div>

                  <span className="bs-add-group-title">Probes &amp; Crosslinkers</span>
                  <div
                    className="bs-add-chip-grid"
                    role="radiogroup"
                    aria-label="Probe and crosslinker electrophiles"
                    onKeyDown={(e) =>
                      handleChipGroupKeyDown(
                        e,
                        probeElectrophiles,
                        electrophileId,
                        handleSelectElectrophile,
                      )
                    }
                  >
                    {probeElectrophiles.map((item, idx) => {
                      const active = electrophileId === item.id;
                      const groupHasActive = probeElectrophiles.some((p) => p.id === electrophileId);
                      return (
                        <button
                          key={item.id}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active || (!groupHasActive && idx === 0) ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-chip ${active ? "is-active" : ""}`}
                          title={`${item.detail} (${item.formula})`}
                          onClick={() => handleSelectElectrophile(item)}
                        >
                          {item.label}
                        </button>
                      );
                    })}
                  </div>

                  {electrophileId === "custom" && (
                    <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr", gap: "8px" }}>
                      <div className="bs-add-field">
                        <label htmlFor={customElecLabelId}>Electrophile Label</label>
                        <input
                          id={customElecLabelId}
                          type="text"
                          className="bs-add-input"
                          disabled={isBusy}
                          value={customElecLabel}
                          onChange={(e) => setCustomElecLabel(e.target.value)}
                          placeholder="e.g. Epoxide-X"
                        />
                      </div>
                      <div className="bs-add-field">
                        <label htmlFor={customElecFormulaId}>Formula (Hill / Parentheses)</label>
                        <input
                          id={customElecFormulaId}
                          type="text"
                          className="bs-add-input mono"
                          disabled={isBusy}
                          value={customElecFormula}
                          onChange={(e) => setCustomElecFormula(e.target.value)}
                          placeholder="C8H8O"
                        />
                      </div>
                    </div>
                  )}
                </div>

                <div className="bs-add-card">
                  <div className="bs-add-section-head">
                    <span className="bs-add-section-label">3. Covalent Mechanism</span>
                  </div>
                  <div
                    className="bs-add-mech-grid"
                    role="radiogroup"
                    aria-label="Covalent adduct mechanism"
                    onKeyDown={handleMechanismKeyDown}
                  >
                    {ADDUCT_MECHANISMS.map((m) => {
                      const active = mechanism === m.id;
                      return (
                        <button
                          key={m.id}
                          ref={(el) => {
                            if (el) mechRefs.current.set(m.id, el);
                            else mechRefs.current.delete(m.id);
                          }}
                          type="button"
                          role="radio"
                          aria-checked={active}
                          tabIndex={active ? 0 : -1}
                          disabled={isBusy}
                          className={`bs-add-mech-btn ${active ? "is-active" : ""}`}
                          onClick={() => {
                            setMechanism(m.id);
                            setBuildStatus(null);
                          }}
                        >
                          <span style={{ fontSize: "11.5px", fontWeight: 650, color: "var(--ink-primary)" }}>
                            {m.label}
                          </span>
                          <span style={{ fontSize: "10px", color: "var(--ink-muted)" }}>{m.note}</span>
                        </button>
                      );
                    })}
                  </div>
                </div>
              </div>

              {/* Right Column: Live Covalent Adduct Result Panel */}
              <div className="bs-add-card">
                <div className="bs-add-section-head">
                  <span className="bs-add-section-label">Live Covalent Adduct Profile</span>
                  <span className="bs-add-pill">{activeAdduct.mechanism_label}</span>
                </div>

                {!activeAdduct.ok ? (
                  <div className="bs-add-status is-error" role="alert">
                    {activeAdduct.error || "Invalid covalent adduct stoichiometry."}
                  </div>
                ) : (
                  <>
                    <div
                      style={{
                        display: "flex",
                        alignItems: "baseline",
                        justifyContent: "space-between",
                        gap: "8px",
                        flexWrap: "wrap",
                      }}
                    >
                      <strong style={{ fontSize: "14px" }}>{activeAdduct.display_name}</strong>
                      <span
                        className="mono"
                        style={{
                          fontSize: "12.5px",
                          fontWeight: 650,
                          color: "var(--accent-ink)",
                          userSelect: "text",
                        }}
                      >
                        {formatChemTypography(activeAdduct.adduct_formula_hill)}
                      </span>
                    </div>

                    <div className="bs-add-summary-grid">
                      <div className="bs-add-kpi">
                        <span className="bs-add-kpi-label">Adduct Formula</span>
                        <span className="bs-add-kpi-val">
                          {formatChemTypography(activeAdduct.adduct_formula_hill)}
                        </span>
                      </div>
                      <div className="bs-add-kpi">
                        <span className="bs-add-kpi-label">Exact Δm (Da)</span>
                        <span className="bs-add-kpi-val">
                          {activeAdduct.delta_mass_da >= 0 ? "+" : ""}
                          {activeAdduct.delta_mass_da.toFixed(4)}
                        </span>
                      </div>
                      <div className="bs-add-kpi">
                        <span className="bs-add-kpi-label">Monoisotopic Mass</span>
                        <span className="bs-add-kpi-val">
                          {activeAdduct.monoisotopic_neutral_mass.toFixed(4)} Da
                        </span>
                      </div>
                    </div>

                    {/* Multi-charge ESI m/z Ladder (+1..+6, +Na, -H) */}
                    <div className="bs-add-section-head" style={{ marginTop: "2px" }}>
                      <span className="bs-add-section-label">Multi-Charge ESI m/z Ladder (+1 to +6, +Na, -H)</span>
                    </div>
                    <div className="bs-add-esi-grid">
                      {activeAdduct.esi_ladder.map((ion) => (
                        <div key={ion.charge_state} className="bs-add-esi-cell">
                          <span className="bs-add-esi-label">
                            {ion.adduct_label} (z={ion.charge > 0 ? `+${ion.charge}` : ion.charge})
                          </span>
                          <span className="bs-add-esi-mz">{ion.mz.toFixed(4)}</span>
                        </div>
                      ))}
                    </div>

                    {/* Isotope Envelope Bar Preview */}
                    <div className="bs-add-section-head" style={{ marginTop: "2px" }}>
                      <span className="bs-add-section-label">
                        Isotope Envelope Preview ([M+H]+ up to M+8)
                      </span>
                    </div>
                    <div className="bs-add-iso-chart" aria-label="Simulated isotope envelope">
                      {activeAdduct.isotope_envelope.map((pk) => (
                        <div
                          key={`${pk.offset_label}-${pk.nominal_offset}`}
                          className="bs-add-iso-col"
                          title={`${pk.offset_label}: m/z ${pk.mz.toFixed(4)} (${pk.relative_intensity.toFixed(1)}%)`}
                        >
                          <span className="bs-add-iso-pct">{pk.relative_intensity.toFixed(1)}%</span>
                          <div className="bs-add-iso-bar-wrap">
                            <div
                              className="bs-add-iso-bar"
                              style={{
                                height: `${Math.max(2, Math.min(100, pk.relative_intensity))}%`,
                              }}
                            />
                          </div>
                          <span className="bs-add-iso-lbl">{pk.offset_label}</span>
                        </div>
                      ))}
                    </div>

                    {activeAdduct.warnings && activeAdduct.warnings.length > 0 && (
                      <div className="bs-add-status is-info">
                        {activeAdduct.warnings.join(" | ")}
                      </div>
                    )}

                    {/* Diagnostic MS/MS Neutral-Loss / Product-Ion Table */}
                    <div className="bs-add-section-head" style={{ marginTop: "2px" }}>
                      <span className="bs-add-section-label">
                        Diagnostic MS/MS Neutral Losses &amp; Product Ions
                      </span>
                    </div>
                    <div className="bs-add-table-wrap">
                      <table className="bs-add-table">
                        <thead>
                          <tr>
                            <th>Diagnostic Feature</th>
                            <th>Type</th>
                            <th className="bs-add-num">Δm / m/z</th>
                            <th>Ion / Loss</th>
                          </tr>
                        </thead>
                        <tbody>
                          {activeAdduct.diagnostic_fragments.map((frag, idx) => (
                            <tr key={`${frag.label}-${idx}`} title={frag.diagnostic_note}>
                              <td>
                                <div style={{ fontWeight: 600 }}>{frag.label}</div>
                                <div style={{ fontSize: "10px", color: "var(--ink-muted)" }}>
                                  {frag.diagnostic_note}
                                </div>
                              </td>
                              <td>
                                <span
                                  className={`bs-add-pill ${frag.kind === "neutral_loss" ? "is-loss" : "is-tier3"}`}
                                >
                                  {frag.kind === "neutral_loss" ? "CNL" : "MS2 Ion"}
                                </span>
                              </td>
                              <td className="bs-add-num" style={{ fontWeight: 650 }}>
                                {frag.kind === "neutral_loss"
                                  ? `-${frag.target_da_or_mz.toFixed(4)} Da`
                                  : frag.target_da_or_mz.toFixed(4)}
                              </td>
                              <td className="mono" style={{ fontSize: "10.5px" }}>
                                {frag.formula_loss_or_ion
                                  ? formatChemTypography(
                                      frag.kind === "neutral_loss" &&
                                        !frag.formula_loss_or_ion.startsWith("-")
                                        ? `-${frag.formula_loss_or_ion}`
                                        : frag.formula_loss_or_ion,
                                    )
                                  : "N/A"}
                              </td>
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </div>

                    <div className="bs-add-actions-inline" style={{ marginTop: "4px" }}>
                      <button
                        type="button"
                        className={`secondary-btn ${isBusy || !onInsertAdductOnCanvas ? "bs-add-btn-disabled" : ""}`}
                        disabled={isBusy || !onInsertAdductOnCanvas}
                        title={
                          onInsertAdductOnCanvas
                            ? `Insert ${activeAdduct.display_name} onto the active document canvas`
                            : "Canvas insertion unavailable: BondSmith canvas handler is not connected."
                        }
                        onClick={() => void handleInsertOnCanvas()}
                      >
                        {onInsertAdductOnCanvas ? "Insert on Canvas" : "Insert on Canvas (Disconnected)"}
                      </button>
                      <button
                        type="button"
                        className={`primary-btn ${isBusy ? "bs-add-btn-disabled" : ""}`}
                        disabled={isBusy}
                        onClick={handleAddToScreeningPanel}
                      >
                        Add to Screening Panel
                      </button>
                    </div>
                  </>
                )}

                {buildStatus && (
                  <div
                    className={`bs-add-status ${
                      buildStatus.tone === "error"
                        ? "is-error"
                        : buildStatus.tone === "info"
                          ? "is-info"
                          : ""
                    }`}
                    role="status"
                    aria-live="polite"
                  >
                    {buildStatus.text}
                  </div>
                )}
              </div>
            </div>
          )}

          {/* ================================================================= */}
          {/* TAB 2: SCREEN .mzML LC-HRMS/MS RUN                                */}
          {/* ================================================================= */}
          {activeTab === "screen_mzml" && (
            <div
              id={`${baseId}-panel-screen`}
              role="tabpanel"
              aria-labelledby={`${baseId}-tab-screen`}
              style={{ display: "flex", flexDirection: "column", gap: "12px" }}
            >
              {/* Active .mzML Status Bar */}
              <div className="bs-add-mzml-bar">
                <div
                  style={{
                    display: "flex",
                    alignItems: "center",
                    gap: "8px",
                    minWidth: 0,
                    flexWrap: "wrap",
                  }}
                >
                  <span className={`bs-add-pill ${hasActiveMzml ? "is-tier1" : "is-tier2"}`}>
                    {hasActiveMzml ? ".mzML Loaded" : "No .mzML Loaded"}
                  </span>
                  <span
                    className="mono"
                    style={{
                      fontSize: "11px",
                      color: "var(--ink-secondary)",
                      overflowWrap: "anywhere",
                    }}
                  >
                    {activeMzmlPath?.trim() ||
                      "Open an LC-HRMS/MS .mzML run in Spectra mode to screen live spectra"}
                  </span>
                </div>
                <span className="mono muted" style={{ fontSize: "11px" }}>
                  {enabledTargetCount} / {screeningTargets.length} targets enabled (max {MAX_SCREEN_CANDIDATES})
                </span>
              </div>

              {/* Curated Panel Loaders */}
              <div className="bs-add-card">
                <div className="bs-add-section-head">
                  <span className="bs-add-section-label">One-Click Curated Screening Panels</span>
                  <div className="bs-add-actions-inline">
                    <button
                      type="button"
                      className="bs-add-text-btn"
                      disabled={isBusy}
                      onClick={() =>
                        setScreeningTargets((prev) => prev.map((t) => ({ ...t, enabled: true })))
                      }
                    >
                      Enable all
                    </button>
                    <button
                      type="button"
                      className="bs-add-text-btn is-danger"
                      disabled={isBusy}
                      onClick={() => setScreeningTargets([])}
                    >
                      Clear panel
                    </button>
                  </div>
                </div>

                <div className="bs-add-panel-grid">
                  {CURATED_PANELS.map((panel) => (
                    <button
                      key={panel.id}
                      type="button"
                      disabled={isBusy}
                      className="bs-add-panel-btn"
                      onClick={() => handleLoadPanel(panel.id, "replace")}
                      title={`${panel.subtitle} (${panel.pairs.length} targets)`}
                    >
                      <span style={{ fontSize: "11.5px", fontWeight: 650, color: "var(--ink-primary)" }}>
                        {panel.label}
                      </span>
                      <span style={{ fontSize: "10px", color: "var(--ink-muted)", lineHeight: 1.3 }}>
                        {panel.pairs.length} curated adducts
                      </span>
                    </button>
                  ))}
                </div>

                {screeningTargets.length > 0 && (
                  <div className="bs-add-target-chips" aria-label="Active screening targets">
                    {screeningTargets.map((t) => {
                      const displayMz =
                        polarity === "positive"
                          ? t.target_mz_pos
                          : t.target_mz_neg ?? Math.max(50, t.monoisotopic_neutral_mass - PROTON_MASS);
                      return (
                        <label key={t.target_id} className="bs-add-target-tag">
                          <input
                            type="checkbox"
                            checked={t.enabled}
                            disabled={isBusy}
                            onChange={() =>
                              setScreeningTargets((prev) =>
                                prev.map((item) =>
                                  item.target_id === t.target_id
                                    ? { ...item, enabled: !item.enabled }
                                    : item,
                                ),
                              )
                            }
                          />
                          <span>{t.name}</span>
                          <span className="mono muted" style={{ fontSize: "9.5px" }}>
                            {displayMz.toFixed(3)}
                          </span>
                          {t.source_panel === "custom" && (
                            <span
                              className="bs-add-pill is-loss"
                              style={{ padding: "0 5px", fontSize: "9px" }}
                            >
                              Custom
                            </span>
                          )}
                        </label>
                      );
                    })}
                  </div>
                )}
              </div>

              {/* Screening Parameters & Run Controls */}
              <div className="bs-add-card">
                <div className="bs-add-section-head">
                  <span className="bs-add-section-label">HRMS / MS2 Matching Criteria</span>
                </div>

                <div className="bs-add-params-grid">
                  <div className="bs-add-field">
                    <label htmlFor={ms1TolId}>MS1 Tolerance (ppm)</label>
                    <input
                      id={ms1TolId}
                      type="number"
                      min={0.5}
                      max={1000}
                      step={0.5}
                      className="bs-add-input mono"
                      disabled={isBusy}
                      value={ms1TolPpm}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        setMs1TolPpm(Number.isFinite(v) ? Math.max(0.5, Math.min(1000, v)) : 5.0);
                      }}
                    />
                  </div>
                  <div className="bs-add-field">
                    <label htmlFor={ms2TolId}>MS2 Tolerance (ppm)</label>
                    <input
                      id={ms2TolId}
                      type="number"
                      min={1}
                      max={1000}
                      step={1}
                      className="bs-add-input mono"
                      disabled={isBusy}
                      value={ms2TolPpm}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        setMs2TolPpm(Number.isFinite(v) ? Math.max(1, Math.min(1000, v)) : 10.0);
                      }}
                    />
                  </div>
                  <div className="bs-add-field">
                    <label htmlFor={minIsoId}>Min Isotope Cosine</label>
                    <input
                      id={minIsoId}
                      type="number"
                      min={0.0}
                      max={1.0}
                      step={0.01}
                      className="bs-add-input mono"
                      disabled={isBusy}
                      value={minIsotopeCosine}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        setMinIsotopeCosine(Number.isFinite(v) ? Math.max(0, Math.min(1, v)) : 0.9);
                      }}
                    />
                  </div>
                  <div className="bs-add-field">
                    <span id={polarityLabelId} className="bs-add-field-lbl">
                      ESI Polarity
                    </span>
                    <div
                      className="bs-add-polarity"
                      role="radiogroup"
                      aria-labelledby={polarityLabelId}
                      onKeyDown={handlePolarityKeyDown}
                    >
                      <button
                        ref={(el) => {
                          if (el) polarityRefs.current.set("positive", el);
                          else polarityRefs.current.delete("positive");
                        }}
                        type="button"
                        role="radio"
                        aria-checked={polarity === "positive"}
                        tabIndex={polarity === "positive" ? 0 : -1}
                        disabled={isBusy}
                        className={`bs-add-pol-btn ${polarity === "positive" ? "is-active" : ""}`}
                        onClick={() => setPolarity("positive")}
                      >
                        Positive
                      </button>
                      <button
                        ref={(el) => {
                          if (el) polarityRefs.current.set("negative", el);
                          else polarityRefs.current.delete("negative");
                        }}
                        type="button"
                        role="radio"
                        aria-checked={polarity === "negative"}
                        tabIndex={polarity === "negative" ? 0 : -1}
                        disabled={isBusy}
                        className={`bs-add-pol-btn ${polarity === "negative" ? "is-active" : ""}`}
                        onClick={() => setPolarity("negative")}
                      >
                        Negative
                      </button>
                    </div>
                  </div>
                </div>

                <div className="bs-add-actions-inline">
                  <button
                    type="button"
                    className={`primary-btn ${
                      isBusy || !onScreenMzml || !hasActiveMzml || enabledTargetCount === 0
                        ? "bs-add-btn-disabled"
                        : ""
                    }`}
                    disabled={isBusy || !onScreenMzml || !hasActiveMzml || enabledTargetCount === 0}
                    title={
                      !onScreenMzml
                        ? "Screening unavailable: BondSmith LC-HRMS/MS engine is not connected."
                        : !hasActiveMzml
                          ? "Load an LC-HRMS/MS .mzML run in Spectra mode to enable screening."
                          : enabledTargetCount === 0
                            ? "Enable at least one adduct target in the screening panel first."
                            : "Screen the active .mzML LC-HRMS/MS run against enabled adduct targets"
                    }
                    onClick={() => void handleScreenActiveMzml()}
                  >
                    {busyTask
                      ? busyTask
                      : !onScreenMzml
                        ? "Connect BondSmith HRMS Engine"
                        : !hasActiveMzml
                          ? "Load .mzML to Screen"
                          : "Screen Active .mzML"}
                  </button>
                  <button
                    type="button"
                    className="secondary-btn"
                    disabled={isBusy || enabledTargetCount === 0}
                    onClick={handlePreviewDemoScreening}
                  >
                    Preview Demo Results
                  </button>
                </div>

                {screenStatus && (
                  <div
                    className={`bs-add-status ${
                      screenStatus.tone === "error"
                        ? "is-error"
                        : screenStatus.tone === "info"
                          ? "is-info"
                          : ""
                    }`}
                    role="status"
                    aria-live="polite"
                  >
                    {screenStatus.text}
                  </div>
                )}
              </div>

              {/* Ranked Results Table */}
              {screenResult && (
                <div className="bs-add-card">
                  <div className="bs-add-section-head">
                    <span className="bs-add-section-label">
                      Ranked Adductomics Hits ({filteredHits.length} / {screenResult.hits.length})
                      {screenResult.is_demo ? " · Synthetic Preview" : ""}
                    </span>
                    <div className="bs-add-actions-inline">
                      <button
                        type="button"
                        disabled={isBusy}
                        className={`bs-add-chip ${tierFilter === "all" ? "is-active" : ""}`}
                        onClick={() => setTierFilter("all")}
                      >
                        All ({screenResult.hits.length})
                      </button>
                      <button
                        type="button"
                        disabled={isBusy}
                        className={`bs-add-chip ${tierFilter === "tier1_confirmed" ? "is-active" : ""}`}
                        onClick={() => setTierFilter("tier1_confirmed")}
                      >
                        Tier 1 ({tierCounts.tier1})
                      </button>
                      <button
                        type="button"
                        disabled={isBusy}
                        className={`bs-add-chip ${tierFilter === "tier2_putative" ? "is-active" : ""}`}
                        onClick={() => setTierFilter("tier2_putative")}
                      >
                        Tier 2 ({tierCounts.tier2})
                      </button>
                      <button
                        type="button"
                        disabled={isBusy}
                        className={`bs-add-chip ${tierFilter === "tier3_ms1_only" ? "is-active" : ""}`}
                        onClick={() => setTierFilter("tier3_ms1_only")}
                      >
                        Tier 3 ({tierCounts.tier3})
                      </button>
                    </div>
                  </div>

                  {screenResult.warnings && screenResult.warnings.length > 0 && (
                    <div className="bs-add-status is-info">
                      {screenResult.warnings.join(" | ")}
                    </div>
                  )}

                  {filteredHits.length === 0 ? (
                    <div
                      style={{
                        padding: "16px",
                        textAlign: "center",
                        color: "var(--ink-muted)",
                        fontSize: "12px",
                      }}
                    >
                      No adduct hits match the selected confidence tier filter.
                    </div>
                  ) : (
                    <div className="bs-add-table-wrap" style={{ maxHeight: "260px" }}>
                      <table className="bs-add-table">
                        <thead>
                          <tr>
                            <th>Confidence</th>
                            <th>Adduct &amp; Formula</th>
                            <th>Ion</th>
                            <th className="bs-add-num">RT Apex (min)</th>
                            <th className="bs-add-num">Observed m/z</th>
                            <th className="bs-add-num">Δppm</th>
                            <th className="bs-add-num">Iso Cosine</th>
                            <th>Matched MS2 Diagnostics</th>
                            <th>Action</th>
                          </tr>
                        </thead>
                        <tbody>
                          {filteredHits.map((hit) => (
                            <tr key={hit.hit_id}>
                              <td>
                                <span className={`bs-add-pill ${tierClass(hit.confidence_tier)}`}>
                                  {tierLabel(hit.confidence_tier)}
                                </span>
                              </td>
                              <td>
                                <div style={{ fontWeight: 650 }}>{hit.adduct_name}</div>
                                <div className="mono muted" style={{ fontSize: "10px" }}>
                                  {formatChemTypography(hit.adduct_formula_hill)}
                                </div>
                              </td>
                              <td>
                                <span className="bs-add-pill">{hit.charge_label}</span>
                              </td>
                              <td className="bs-add-num">{hit.apex_rt_min.toFixed(2)}</td>
                              <td
                                className="bs-add-num"
                                title={`Theoretical m/z: ${hit.theoretical_mz.toFixed(4)}`}
                              >
                                <strong>{hit.observed_mz.toFixed(4)}</strong>
                              </td>
                              <td className="bs-add-num">
                                {hit.ms1_error_ppm >= 0 ? "+" : ""}
                                {hit.ms1_error_ppm.toFixed(2)}
                              </td>
                              <td className="bs-add-num">{hit.isotope_cosine.toFixed(3)}</td>
                              <td>
                                {hit.matched_ms2_diagnostics.length > 0 ? (
                                  <div style={{ display: "flex", flexWrap: "wrap", gap: "4px" }}>
                                    {hit.matched_ms2_diagnostics.map((diag, i) => (
                                      <span
                                        key={`${hit.hit_id}-f-${i}`}
                                        className="bs-add-pill"
                                        title={`Expected ${diag.expected_da_or_mz.toFixed(4)}, observed ${diag.observed_da_or_mz.toFixed(4)} (${diag.error_ppm >= 0 ? "+" : ""}${diag.error_ppm.toFixed(1)} ppm)`}
                                      >
                                        {diag.rule_label}
                                      </span>
                                    ))}
                                  </div>
                                ) : (
                                  <span className="muted" style={{ fontSize: "10.5px" }}>
                                    MS1 precursor + isotope only
                                  </span>
                                )}
                              </td>
                              <td>
                                <button
                                  type="button"
                                  className={`secondary-btn ${
                                    isBusy || Boolean(screenResult.is_demo) || !onPlotAdductEic
                                      ? "bs-add-btn-disabled"
                                      : ""
                                  }`}
                                  disabled={isBusy || Boolean(screenResult.is_demo) || !onPlotAdductEic}
                                  title={
                                    screenResult.is_demo
                                      ? "EIC plotting requires screening a real .mzML run"
                                      : !onPlotAdductEic
                                        ? "EIC plotting unavailable: BondSmith spectra plotter is not connected."
                                        : `Plot EIC at m/z ${hit.observed_mz.toFixed(4)}`
                                  }
                                  onClick={() => void handlePlotEic(hit)}
                                >
                                  {screenResult.is_demo
                                    ? "Demo Only"
                                    : !onPlotAdductEic
                                      ? "Plotter Disconnected"
                                      : "Plot EIC"}
                                </button>
                              </td>
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </div>
                  )}
                </div>
              )}
            </div>
          )}
        </div>

        <footer className="bs-add-footer">
          <span className="muted" style={{ fontSize: "11px" }}>
            {busyTask
              ? busyTask
              : "IUPAC monoisotopic masses · M..M+8 isotope convolution · Tier 1/2/3 MS/MS scoring"}
          </span>
          <div className="bs-add-footer-right">
            <button
              type="button"
              className={`secondary-btn ${isBusy ? "bs-add-btn-disabled" : ""}`}
              disabled={isBusy}
              onClick={() => {
                if (!isBusyRef.current) onClose();
              }}
            >
              Close
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

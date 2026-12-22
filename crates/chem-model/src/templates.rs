//! Curated offline structure & protecting-group template library.
//!
//! Provides instant-stamp organic, bioorganic, organometallic, and medicinal-chemistry
//! templates organized by category with canonical SMILES, formula hints, and searchable tags.

use serde::Serialize;

/// A single curated instant-stamp chemical template.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub struct ChemTemplate {
    pub id: &'static str,
    pub name: &'static str,
    pub abbrev: &'static str,
    pub category: &'static str,
    pub smiles: &'static str,
    pub formula_hint: &'static str,
    pub tags: &'static [&'static str],
}

/// Ordered canonical category names available in [`all_templates`].
pub const TEMPLATE_CATEGORIES: &[&str] = &[
    "Protecting Groups",
    "Catalyst Ligands",
    "Bicyclics & Rings",
    "Amino Acids",
    "Nucleobases",
    "Sugars",
    "Heterocycles",
    "Functional Scaffolds",
];

const TEMPLATES: &[ChemTemplate] = &[
    // =========================================================================
    // Protecting Groups (16)
    // =========================================================================
    ChemTemplate {
        id: "pg_boc",
        name: "tert-Butoxycarbonyl",
        abbrev: "Boc",
        category: "Protecting Groups",
        smiles: "*C(=O)OC(C)(C)C",
        formula_hint: "C5H9O2",
        tags: &["protecting group", "amine", "carbamate", "acid-labile", "tfa"],
    },
    ChemTemplate {
        id: "pg_fmoc",
        name: "9-Fluorenylmethoxycarbonyl",
        abbrev: "Fmoc",
        category: "Protecting Groups",
        smiles: "*C(=O)OCC1c2ccccc2-c3ccccc13",
        formula_hint: "C15H11O2",
        tags: &["protecting group", "amine", "carbamate", "base-labile", "peptide", "spps"],
    },
    ChemTemplate {
        id: "pg_cbz",
        name: "Benzyloxycarbonyl",
        abbrev: "Cbz",
        category: "Protecting Groups",
        smiles: "*C(=O)OCc1ccccc1",
        formula_hint: "C8H7O2",
        tags: &["protecting group", "amine", "carbamate", "hydrogenolysis", "z"],
    },
    ChemTemplate {
        id: "pg_tbs",
        name: "tert-Butyldimethylsilyl",
        abbrev: "TBS",
        category: "Protecting Groups",
        smiles: "*[Si](C)(C)C(C)(C)C",
        formula_hint: "C6H15Si",
        tags: &["protecting group", "alcohol", "silyl", "tbdms", "tbaf"],
    },
    ChemTemplate {
        id: "pg_tips",
        name: "Triisopropylsilyl",
        abbrev: "TIPS",
        category: "Protecting Groups",
        smiles: "*[Si](C(C)C)(C(C)C)C(C)C",
        formula_hint: "C9H21Si",
        tags: &["protecting group", "alcohol", "alkyne", "silyl", "tbaf"],
    },
    ChemTemplate {
        id: "pg_tms",
        name: "Trimethylsilyl",
        abbrev: "TMS",
        category: "Protecting Groups",
        smiles: "*[Si](C)(C)C",
        formula_hint: "C3H9Si",
        tags: &["protecting group", "alcohol", "alkyne", "silyl"],
    },
    ChemTemplate {
        id: "pg_pmb",
        name: "para-Methoxybenzyl",
        abbrev: "PMB",
        category: "Protecting Groups",
        smiles: "*Cc1ccc(OC)cc1",
        formula_hint: "C8H9O",
        tags: &["protecting group", "alcohol", "ether", "ddq", "oxidative"],
    },
    ChemTemplate {
        id: "pg_mom",
        name: "Methoxymethyl",
        abbrev: "MOM",
        category: "Protecting Groups",
        smiles: "*COC",
        formula_hint: "C2H5O",
        tags: &["protecting group", "alcohol", "acetal", "acid-labile"],
    },
    ChemTemplate {
        id: "pg_thp",
        name: "Tetrahydropyranyl",
        abbrev: "THP",
        category: "Protecting Groups",
        smiles: "*C1CCCCO1",
        formula_hint: "C5H9O",
        tags: &["protecting group", "alcohol", "acetal", "acid-labile"],
    },
    ChemTemplate {
        id: "pg_ts",
        name: "para-Toluenesulfonyl (Tosyl)",
        abbrev: "Ts",
        category: "Protecting Groups",
        smiles: "*S(=O)(=O)c1ccc(C)cc1",
        formula_hint: "C7H7O2S",
        tags: &["protecting group", "tosyl", "sulfonamide", "leaving group", "amine", "alcohol"],
    },
    ChemTemplate {
        id: "pg_ms",
        name: "Methanesulfonyl (Mesyl)",
        abbrev: "Ms",
        category: "Protecting Groups",
        smiles: "*S(=O)(=O)C",
        formula_hint: "CH3O2S",
        tags: &["protecting group", "mesyl", "sulfonate", "leaving group"],
    },
    ChemTemplate {
        id: "pg_tf",
        name: "Trifluoromethanesulfonyl (Triflyl)",
        abbrev: "Tf",
        category: "Protecting Groups",
        smiles: "*S(=O)(=O)C(F)(F)F",
        formula_hint: "CF3O2S",
        tags: &["protecting group", "triflyl", "triflate", "leaving group", "cross-coupling"],
    },
    ChemTemplate {
        id: "pg_bn",
        name: "Benzyl",
        abbrev: "Bn",
        category: "Protecting Groups",
        smiles: "*Cc1ccccc1",
        formula_hint: "C7H7",
        tags: &["protecting group", "benzyl", "alcohol", "amine", "hydrogenolysis"],
    },
    ChemTemplate {
        id: "pg_ac",
        name: "Acetyl",
        abbrev: "Ac",
        category: "Protecting Groups",
        smiles: "*C(=O)C",
        formula_hint: "C2H3O",
        tags: &["protecting group", "acetyl", "ester", "amide", "acyl"],
    },
    ChemTemplate {
        id: "pg_bz",
        name: "Benzoyl",
        abbrev: "Bz",
        category: "Protecting Groups",
        smiles: "*C(=O)c1ccccc1",
        formula_hint: "C7H5O",
        tags: &["protecting group", "benzoyl", "ester", "amide", "acyl"],
    },
    ChemTemplate {
        id: "pg_piv",
        name: "Pivaloyl",
        abbrev: "Piv",
        category: "Protecting Groups",
        smiles: "*C(=O)C(C)(C)C",
        formula_hint: "C5H9O",
        tags: &["protecting group", "pivaloyl", "ester", "acyl", "bulky"],
    },
    // =========================================================================
    // Catalyst Ligands (9)
    // =========================================================================
    ChemTemplate {
        id: "lig_pph3",
        name: "Triphenylphosphine",
        abbrev: "PPh3",
        category: "Catalyst Ligands",
        smiles: "c1ccc(P(c2ccccc2)c3ccccc3)cc1",
        formula_hint: "C18H15P",
        tags: &["ligand", "phosphine", "palladium", "suzuki", "wittig"],
    },
    ChemTemplate {
        id: "lig_binap",
        name: "2,2'-Bis(diphenylphosphino)-1,1'-binaphthyl",
        abbrev: "BINAP",
        category: "Catalyst Ligands",
        smiles: "c1ccc(P(c2ccccc2)c3ccc4ccccc4c3-c5c(P(c6ccccc6)c7ccccc7)ccc8ccccc58)cc1",
        formula_hint: "C44H32P2",
        tags: &["ligand", "chiral", "diphosphine", "asymmetric", "hydrogenation", "buchwald"],
    },
    ChemTemplate {
        id: "lig_xphos",
        name: "2-Dicyclohexylphosphino-2',4',6'-triisopropylbiphenyl",
        abbrev: "XPhos",
        category: "Catalyst Ligands",
        smiles: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C3CCCCC3)C4CCCCC4)c(C(C)C)c1",
        formula_hint: "C33H49P",
        tags: &["ligand", "buchwald", "biaryl", "phosphine", "palladium", "cross-coupling"],
    },
    ChemTemplate {
        id: "lig_sphos",
        name: "2-Dicyclohexylphosphino-2',6'-dimethoxybiphenyl",
        abbrev: "SPhos",
        category: "Catalyst Ligands",
        smiles: "COc1cccc(OC)c1-c2ccccc2P(C3CCCCC3)C4CCCCC4",
        formula_hint: "C26H35O2P",
        tags: &["ligand", "buchwald", "biaryl", "phosphine", "suzuki", "palladium"],
    },
    ChemTemplate {
        id: "lig_dppf",
        name: "1,1'-Bis(diphenylphosphino)ferrocene",
        abbrev: "dppf",
        category: "Catalyst Ligands",
        smiles: "c1ccc(P(c2ccccc2)[c-]3cccc3)cc1.c4ccc(P(c5ccccc5)[c-]6cccc6)cc4.[Fe+2]",
        formula_hint: "C34H28FeP2",
        tags: &["ligand", "diphosphine", "ferrocene", "palladium", "cross-coupling"],
    },
    ChemTemplate {
        id: "lig_dppp",
        name: "1,3-Bis(diphenylphosphino)propane",
        abbrev: "dppp",
        category: "Catalyst Ligands",
        smiles: "c1ccc(P(CCCP(c2ccccc2)c3ccccc3)c4ccccc4)cc1",
        formula_hint: "C27H26P2",
        tags: &["ligand", "diphosphine", "nickel", "palladium", "kumada"],
    },
    ChemTemplate {
        id: "lig_bpy",
        name: "2,2'-Bipyridine",
        abbrev: "bpy",
        category: "Catalyst Ligands",
        smiles: "c1ccc(-c2ccccn2)nc1",
        formula_hint: "C10H8N2",
        tags: &["ligand", "bipyridine", "bidentate", "photoredox", "nickel", "copper"],
    },
    ChemTemplate {
        id: "lig_phen",
        name: "1,10-Phenanthroline",
        abbrev: "phen",
        category: "Catalyst Ligands",
        smiles: "c1ccnc2c1ccc3cccnc23",
        formula_hint: "C12H8N2",
        tags: &["ligand", "phenanthroline", "bidentate", "copper", "nickel"],
    },
    ChemTemplate {
        id: "lig_imes",
        name: "1,3-Bis(2,4,6-trimethylphenyl)imidazol-2-ylidene",
        abbrev: "IMes",
        category: "Catalyst Ligands",
        smiles: "Cc1cc(C)c(N2C=CN(c3c(C)cc(C)cc3C)[C]2)c(C)c1",
        formula_hint: "C21H24N2",
        tags: &["ligand", "nhc", "carbene", "ruthenium", "palladium", "metathesis"],
    },
    // =========================================================================
    // Bicyclics & Rings (12)
    // =========================================================================
    ChemTemplate {
        id: "ring_adamantane",
        name: "Adamantane",
        abbrev: "Ad",
        category: "Bicyclics & Rings",
        smiles: "C1C2CC3CC1CC(C2)C3",
        formula_hint: "C10H16",
        tags: &["bicyclic", "polycyclic", "cage", "diamondoid", "aliphatic"],
    },
    ChemTemplate {
        id: "ring_norbornane",
        name: "Norbornane",
        abbrev: "Nbn",
        category: "Bicyclics & Rings",
        smiles: "C1CC2CCC1C2",
        formula_hint: "C7H12",
        tags: &["bicyclic", "bridged", "bicyclo[2.2.1]heptane"],
    },
    ChemTemplate {
        id: "ring_decalin",
        name: "Decalin",
        abbrev: "Dec",
        category: "Bicyclics & Rings",
        smiles: "C1CCC2CCCCC2C1",
        formula_hint: "C10H18",
        tags: &["bicyclic", "fused", "decahydronaphthalene"],
    },
    ChemTemplate {
        id: "ring_bicyclo222",
        name: "Bicyclo[2.2.2]octane",
        abbrev: "BCO",
        category: "Bicyclics & Rings",
        smiles: "C1CC2CCC1CC2",
        formula_hint: "C8H14",
        tags: &["bicyclic", "bridged", "bioisostere", "phenyl-isostere"],
    },
    ChemTemplate {
        id: "ring_spiro45",
        name: "Spiro[4.5]decane",
        abbrev: "Spiro[4.5]",
        category: "Bicyclics & Rings",
        smiles: "C1CCC2(C1)CCCCC2",
        formula_hint: "C10H18",
        tags: &["spiro", "bicyclic", "aliphatic"],
    },
    ChemTemplate {
        id: "ring_gonane",
        name: "Steroid Core (Gonane)",
        abbrev: "Gonane",
        category: "Bicyclics & Rings",
        smiles: "C1CCCC2CCC3C4CCCC4CCC3C12",
        formula_hint: "C17H28",
        tags: &["steroid", "gonane", "tetracyclic", "natural product"],
    },
    ChemTemplate {
        id: "ring_porphyrin",
        name: "Porphyrin (Porphine)",
        abbrev: "Por",
        category: "Bicyclics & Rings",
        smiles: "C1=CC2=CC3=NC(=CC4=CC=C(N4)C=C5C=CC(=N5)C=C1N2)C=C3",
        formula_hint: "C20H14N4",
        tags: &["macrocycle", "porphyrin", "heme", "tetrapyrrole", "photocatalyst"],
    },
    ChemTemplate {
        id: "ring_crown6",
        name: "18-Crown-6",
        abbrev: "18-C-6",
        category: "Bicyclics & Rings",
        smiles: "C1COCCOCCOCCOCCOCCO1",
        formula_hint: "C12H24O6",
        tags: &["macrocycle", "crown ether", "crown-6", "phase-transfer", "potassium"],
    },
    ChemTemplate {
        id: "ring_naphthalene",
        name: "Naphthalene",
        abbrev: "Naph",
        category: "Bicyclics & Rings",
        smiles: "c1ccc2ccccc2c1",
        formula_hint: "C10H8",
        tags: &["aromatic", "bicyclic", "pah", "fused"],
    },
    ChemTemplate {
        id: "ring_anthracene",
        name: "Anthracene",
        abbrev: "Anth",
        category: "Bicyclics & Rings",
        smiles: "c1ccc2cc3ccccc3cc2c1",
        formula_hint: "C14H10",
        tags: &["aromatic", "tricyclic", "pah", "fused"],
    },
    ChemTemplate {
        id: "ring_phenanthrene",
        name: "Phenanthrene",
        abbrev: "Phen",
        category: "Bicyclics & Rings",
        smiles: "c1ccc2c(c1)ccc3ccccc23",
        formula_hint: "C14H10",
        tags: &["aromatic", "tricyclic", "pah", "fused"],
    },
    ChemTemplate {
        id: "ring_pyrene",
        name: "Pyrene",
        abbrev: "Pyr",
        category: "Bicyclics & Rings",
        smiles: "c1cc2ccc3cccc4ccc(c1)c2c34",
        formula_hint: "C16H10",
        tags: &["aromatic", "tetracyclic", "pah", "fluorophore"],
    },
    // =========================================================================
    // Amino Acids (8)
    // =========================================================================
    ChemTemplate {
        id: "aa_ala",
        name: "L-Alanine",
        abbrev: "L-Ala",
        category: "Amino Acids",
        smiles: "N[C@@H](C)C(=O)O",
        formula_hint: "C3H7NO2",
        tags: &["amino acid", "alanine", "aliphatic", "peptide"],
    },
    ChemTemplate {
        id: "aa_phe",
        name: "L-Phenylalanine",
        abbrev: "L-Phe",
        category: "Amino Acids",
        smiles: "N[C@@H](Cc1ccccc1)C(=O)O",
        formula_hint: "C9H11NO2",
        tags: &["amino acid", "phenylalanine", "aromatic", "peptide"],
    },
    ChemTemplate {
        id: "aa_trp",
        name: "L-Tryptophan",
        abbrev: "L-Trp",
        category: "Amino Acids",
        smiles: "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
        formula_hint: "C11H12N2O2",
        tags: &["amino acid", "tryptophan", "indole", "aromatic", "peptide"],
    },
    ChemTemplate {
        id: "aa_pro",
        name: "L-Proline",
        abbrev: "L-Pro",
        category: "Amino Acids",
        smiles: "O=C(O)[C@@H]1CCCN1",
        formula_hint: "C5H9NO2",
        tags: &["amino acid", "proline", "secondary amine", "organocatalyst", "peptide"],
    },
    ChemTemplate {
        id: "aa_tyr",
        name: "L-Tyrosine",
        abbrev: "L-Tyr",
        category: "Amino Acids",
        smiles: "N[C@@H](Cc1ccc(O)cc1)C(=O)O",
        formula_hint: "C9H11NO3",
        tags: &["amino acid", "tyrosine", "phenol", "aromatic", "peptide"],
    },
    ChemTemplate {
        id: "aa_his",
        name: "L-Histidine",
        abbrev: "L-His",
        category: "Amino Acids",
        smiles: "N[C@@H](Cc1c[nH]cn1)C(=O)O",
        formula_hint: "C6H9N3O2",
        tags: &["amino acid", "histidine", "imidazole", "basic", "peptide"],
    },
    ChemTemplate {
        id: "aa_lys",
        name: "L-Lysine",
        abbrev: "L-Lys",
        category: "Amino Acids",
        smiles: "N[C@@H](CCCCN)C(=O)O",
        formula_hint: "C6H14N2O2",
        tags: &["amino acid", "lysine", "basic", "amine", "peptide"],
    },
    ChemTemplate {
        id: "aa_glu",
        name: "L-Glutamic Acid",
        abbrev: "L-Glu",
        category: "Amino Acids",
        smiles: "N[C@@H](CCC(=O)O)C(=O)O",
        formula_hint: "C5H9NO4",
        tags: &["amino acid", "glutamic acid", "glutamate", "acidic", "peptide"],
    },
    // =========================================================================
    // Nucleobases (5)
    // =========================================================================
    ChemTemplate {
        id: "nuc_adenine",
        name: "Adenine",
        abbrev: "Ade",
        category: "Nucleobases",
        smiles: "Nc1ncnc2[nH]cnc12",
        formula_hint: "C5H5N5",
        tags: &["nucleobase", "purine", "dna", "rna", "adenosine"],
    },
    ChemTemplate {
        id: "nuc_guanine",
        name: "Guanine",
        abbrev: "Gua",
        category: "Nucleobases",
        smiles: "Nc1nc2[nH]cnc2c(=O)[nH]1",
        formula_hint: "C5H5N5O",
        tags: &["nucleobase", "purine", "dna", "rna", "guanosine"],
    },
    ChemTemplate {
        id: "nuc_cytosine",
        name: "Cytosine",
        abbrev: "Cyt",
        category: "Nucleobases",
        smiles: "Nc1cc[nH]c(=O)n1",
        formula_hint: "C4H5N3O",
        tags: &["nucleobase", "pyrimidine", "dna", "rna", "cytidine"],
    },
    ChemTemplate {
        id: "nuc_thymine",
        name: "Thymine",
        abbrev: "Thy",
        category: "Nucleobases",
        smiles: "Cc1c[nH]c(=O)[nH]c1=O",
        formula_hint: "C5H6N2O2",
        tags: &["nucleobase", "pyrimidine", "dna", "thymidine"],
    },
    ChemTemplate {
        id: "nuc_uracil",
        name: "Uracil",
        abbrev: "Ura",
        category: "Nucleobases",
        smiles: "O=c1cc[nH]c(=O)[nH]1",
        formula_hint: "C4H4N2O2",
        tags: &["nucleobase", "pyrimidine", "rna", "uridine"],
    },
    // =========================================================================
    // Sugars (2)
    // =========================================================================
    ChemTemplate {
        id: "sug_b_d_glucose",
        name: "beta-D-Glucose",
        abbrev: "b-D-Glc",
        category: "Sugars",
        smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        formula_hint: "C6H12O6",
        tags: &["sugar", "carbohydrate", "pyranose", "hexose", "glucose"],
    },
    ChemTemplate {
        id: "sug_b_d_ribose",
        name: "beta-D-Ribose",
        abbrev: "b-D-Rib",
        category: "Sugars",
        smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O",
        formula_hint: "C5H10O5",
        tags: &["sugar", "carbohydrate", "furanose", "pentose", "rna", "ribose"],
    },
    // =========================================================================
    // Heterocycles (6)
    // =========================================================================
    ChemTemplate {
        id: "het_pyridine",
        name: "Pyridine",
        abbrev: "Py",
        category: "Heterocycles",
        smiles: "c1ccncc1",
        formula_hint: "C5H5N",
        tags: &["heterocycle", "aromatic", "azine", "base", "solvent"],
    },
    ChemTemplate {
        id: "het_indole",
        name: "Indole",
        abbrev: "Ind",
        category: "Heterocycles",
        smiles: "c1ccc2[nH]ccc2c1",
        formula_hint: "C8H7N",
        tags: &["heterocycle", "aromatic", "bicyclic", "medchem"],
    },
    ChemTemplate {
        id: "het_quinoline",
        name: "Quinoline",
        abbrev: "Quin",
        category: "Heterocycles",
        smiles: "c1ccc2ncccc2c1",
        formula_hint: "C9H7N",
        tags: &["heterocycle", "aromatic", "bicyclic", "medchem"],
    },
    ChemTemplate {
        id: "het_imidazole",
        name: "Imidazole",
        abbrev: "Im",
        category: "Heterocycles",
        smiles: "c1c[nH]cn1",
        formula_hint: "C3H4N2",
        tags: &["heterocycle", "aromatic", "azole", "base", "catalyst"],
    },
    ChemTemplate {
        id: "het_thiophene",
        name: "Thiophene",
        abbrev: "Th",
        category: "Heterocycles",
        smiles: "c1ccsc1",
        formula_hint: "C4H4S",
        tags: &["heterocycle", "aromatic", "sulfur", "materials"],
    },
    ChemTemplate {
        id: "het_piperidine",
        name: "Piperidine",
        abbrev: "Pip",
        category: "Heterocycles",
        smiles: "C1CCNCC1",
        formula_hint: "C5H11N",
        tags: &["heterocycle", "saturated", "amine", "medchem", "fmoc"],
    },
    // =========================================================================
    // Functional Scaffolds (6)
    // =========================================================================
    ChemTemplate {
        id: "scaf_bpin",
        name: "Pinacolboronate Ester",
        abbrev: "Bpin",
        category: "Functional Scaffolds",
        smiles: "*B1OC(C)(C)C(C)(C)O1",
        formula_hint: "C6H12BO2",
        tags: &["scaffold", "boronate", "suzuki", "cross-coupling", "borylation"],
    },
    ChemTemplate {
        id: "scaf_boronic_acid",
        name: "Phenylboronic Acid",
        abbrev: "PhB(OH)2",
        category: "Functional Scaffolds",
        smiles: "OB(O)c1ccccc1",
        formula_hint: "C6H7BO2",
        tags: &["scaffold", "boronic acid", "suzuki", "cross-coupling"],
    },
    ChemTemplate {
        id: "scaf_triazole",
        name: "1,2,3-Triazole",
        abbrev: "Triazole",
        category: "Functional Scaffolds",
        smiles: "c1cn[nH]n1",
        formula_hint: "C2H3N3",
        tags: &["scaffold", "click", "cuaac", "bioisostere", "heterocycle"],
    },
    ChemTemplate {
        id: "scaf_coumarin",
        name: "Coumarin",
        abbrev: "Coum",
        category: "Functional Scaffolds",
        smiles: "O=c1ccc2ccccc2o1",
        formula_hint: "C9H6O2",
        tags: &["scaffold", "fluorophore", "lactone", "natural product"],
    },
    ChemTemplate {
        id: "scaf_benzimidazole",
        name: "Benzimidazole",
        abbrev: "Bzm",
        category: "Functional Scaffolds",
        smiles: "c1ccc2[nH]cnc2c1",
        formula_hint: "C7H6N2",
        tags: &["scaffold", "privileged", "medchem", "heterocycle"],
    },
    ChemTemplate {
        id: "scaf_morpholine",
        name: "Morpholine",
        abbrev: "Morph",
        category: "Functional Scaffolds",
        smiles: "C1COCCN1",
        formula_hint: "C4H9NO",
        tags: &["scaffold", "medchem", "solubilizing", "amine"],
    },
];

/// Returns the complete curated offline template catalog.
#[must_use]
pub fn all_templates() -> &'static [ChemTemplate] {
    TEMPLATES
}

/// Returns all canonical category names in display order.
#[must_use]
pub fn template_categories() -> &'static [&'static str] {
    TEMPLATE_CATEGORIES
}

/// Returns all templates belonging to `category` (case-insensitive match).
#[must_use]
pub fn templates_by_category(category: &str) -> Vec<&'static ChemTemplate> {
    let target = category.trim().to_ascii_lowercase();
    TEMPLATES
        .iter()
        .filter(|t| t.category.to_ascii_lowercase() == target)
        .collect()
}

/// Looks up a single template by its exact unique `id`.
#[must_use]
pub fn get_template(id: &str) -> Option<&'static ChemTemplate> {
    TEMPLATES.iter().find(|t| t.id == id)
}

/// Searches templates case-insensitively across `id`, `abbrev`, `name`, `category`,
/// `formula_hint`, and `tags`.
///
/// Multi-word queries require every whitespace-separated token to match at least one field.
/// Exact abbreviation/ID matches are ranked ahead of prefix and substring matches.
#[must_use]
pub fn search_templates(query: &str) -> Vec<&'static ChemTemplate> {
    let trimmed = query.trim();
    if trimmed.is_empty() {
        return TEMPLATES.iter().collect();
    }

    let q_lower = trimmed.to_ascii_lowercase();
    let tokens: Vec<&str> = q_lower.split_whitespace().collect();

    let mut scored: Vec<(u8, usize, &'static ChemTemplate)> = Vec::new();

    for (idx, tmpl) in TEMPLATES.iter().enumerate() {
        let id_l = tmpl.id.to_ascii_lowercase();
        let abbrev_l = tmpl.abbrev.to_ascii_lowercase();
        let name_l = tmpl.name.to_ascii_lowercase();
        let cat_l = tmpl.category.to_ascii_lowercase();
        let form_l = tmpl.formula_hint.to_ascii_lowercase();

        let all_match = tokens.iter().all(|tok| {
            id_l.contains(tok)
                || abbrev_l.contains(tok)
                || name_l.contains(tok)
                || cat_l.contains(tok)
                || form_l.contains(tok)
                || tmpl
                    .tags
                    .iter()
                    .any(|tag| tag.to_ascii_lowercase().contains(tok))
        });

        if !all_match {
            continue;
        }

        let rank = if abbrev_l == q_lower || id_l == q_lower || name_l == q_lower {
            0
        } else if abbrev_l.starts_with(&q_lower) || name_l.starts_with(&q_lower) {
            1
        } else if cat_l == q_lower || cat_l.starts_with(&q_lower) {
            2
        } else {
            3
        };

        scored.push((rank, idx, tmpl));
    }

    scored.sort_by_key(|&(rank, idx, _)| (rank, idx));
    scored.into_iter().map(|(_, _, t)| t).collect()
}

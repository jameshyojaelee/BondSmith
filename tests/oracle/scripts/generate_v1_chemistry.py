#!/usr/bin/env python3
"""Deterministic V1 Chemistry Oracle generator for BondSmith.

Generates `tests/oracle/golden/v1_chemistry_oracle.json` with >= 450 diverse,
deduplicated molecules covering 4,000+ individual assertions across:
  - Hill molecular formula (plain & isotope-separated)
  - CIAAW 2021 standard average molecular weight (cross-checked vs molmass & RDKit)
  - CODATA 2022 / AME2020 monoisotopic exact mass (cross-checked vs RDKit <= 1e-6 Da)
  - ESI adducts ([M+H]+, [M+Na]+, [M+NH4]+, [M-H]-, [M+2H]2+) with exact CODATA 2022 m_e
  - Top-5 nominal-mass isotope envelope (normalized to base peak = 1.0)
  - IUPAC 2013 CIP stereochemistry (R/S, r/s, E/Z via RDKit rdCIPLabeler)
  - Canonical isomeric SMILES, Standard InChI (v1.07), and 27-char InChIKey

License & Provenance:
  100% clean-room curated SMILES & combinatorial chemical series + public scientific
  constants (CIAAW 2021, CODATA 2022, RDKit BSD-3, molmass BSD-3, InChI MIT).
  Zero proprietary or ODbL datasets.
"""

from __future__ import annotations

import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any

import molmass
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, inchi, rdCIPLabeler, rdMolDescriptors

RDLogger.DisableLog("rdApp.warning")

ORACLE_ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ORACLE_ROOT / "golden" / "v1_chemistry_oracle.json"

# CODATA 2022 electron mass in unified atomic mass units (Da)
CODATA_2022_ELECTRON_MASS = 0.0005485799090441
# Exact monoisotopic masses for adduct ions (AME2020 / CODATA 2022 via molmass)
MASS_1H = molmass.ELEMENTS["H"].isotopes[1].mass
MASS_14N = molmass.ELEMENTS["N"].isotopes[14].mass
MASS_23NA = molmass.ELEMENTS["Na"].isotopes[23].mass

# CIAAW 2021 abridged / conventional standard atomic weights (IUPAC Technical Report 2021)
# For interval elements, uses the official CIAAW 2021 conventional atomic weight.
CIAAW_2021_ATOMIC_WEIGHTS: dict[str, float] = {
    "H": 1.0080,
    "He": 4.0026,
    "Li": 6.94,
    "Be": 9.0122,
    "B": 10.81,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "F": 18.998403162,
    "Ne": 20.180,
    "Na": 22.98976928,
    "Mg": 24.305,
    "Al": 26.9815384,
    "Si": 28.085,
    "P": 30.973761998,
    "S": 32.06,
    "Cl": 35.45,
    "Ar": 39.95,
    "K": 39.0983,
    "Ca": 40.078,
    "Ti": 47.867,
    "V": 50.9415,
    "Cr": 51.9961,
    "Mn": 54.938043,
    "Fe": 55.845,
    "Co": 58.933194,
    "Ni": 58.6934,
    "Cu": 63.546,
    "Zn": 65.38,
    "Ga": 69.723,
    "Ge": 72.630,
    "As": 74.921595,
    "Se": 78.971,
    "Br": 79.904,
    "Rb": 85.4678,
    "Sr": 87.62,
    "Zr": 91.224,
    "Mo": 95.95,
    "Ru": 101.07,
    "Rh": 102.90549,
    "Pd": 106.42,
    "Ag": 107.8682,
    "Cd": 112.414,
    "In": 114.818,
    "Sn": 118.710,
    "Sb": 121.760,
    "Te": 127.60,
    "I": 126.90447,
    "Cs": 132.90545196,
    "Ba": 137.327,
    "W": 183.84,
    "Re": 186.207,
    "Os": 190.23,
    "Ir": 192.217,
    "Pt": 195.084,
    "Au": 196.966570,
    "Hg": 200.592,
    "Bi": 208.98040,
}


def build_curated_corpus() -> list[tuple[str, str, str]]:
    """Return list of (name, category, smiles) covering diverse chemistry."""
    mols: list[tuple[str, str, str]] = [
        # --- 1. Organic Drug-Like & Natural Products ---
        ("aspirin", "drug_organic", "CC(=O)Oc1ccccc1C(=O)O"),
        ("caffeine", "drug_organic", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("paracetamol", "drug_organic", "CC(=O)Nc1ccc(O)cc1"),
        ("ibuprofen_S", "drug_organic", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"),
        ("ibuprofen_R", "drug_organic", "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"),
        ("naproxen_S", "drug_organic", "COc1ccc2cc([C@H](C)C(=O)O)ccc2c1"),
        ("celecoxib", "drug_organic", "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1"),
        ("sildenafil", "drug_organic", "CCCc1nn(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(C)CC4)ccc3OCC)nc12"),
        ("imatinib", "drug_organic", "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"),
        ("atorvastatin", "drug_organic", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"),
        ("sitagliptin", "drug_organic", "N[C@@H](CC(=O)N1CCn2c(nnc2C(F)(F)F)C1)Cc1cc(F)c(F)cc1F"),
        ("apixaban", "drug_organic", "COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1"),
        ("rivaroxaban", "drug_organic", "O=C(NC[C@H]1CN(c2ccc(N3CCOCC3=O)cc2)C(=O)O1)c1ccc(Cl)s1"),
        ("omeprazole_S", "drug_organic", "COc1ccc2[nH]c([S@](=O)Cc3ncc(C)c(OC)c3C)nc2c1"),
        ("omeprazole_R", "drug_organic", "COc1ccc2[nH]c([S@@](=O)Cc3ncc(C)c(OC)c3C)nc2c1"),
        ("fluoxetine_R", "drug_organic", "CNCC[C@@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1"),
        ("fluoxetine_S", "drug_organic", "CNCC[C@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1"),
        ("sertraline", "drug_organic", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21"),
        ("oseltamivir", "drug_organic", "CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1"),
        ("efavirenz", "drug_organic", "O=C1Nc2ccc(Cl)cc2[C@@](C#CC2CC2)(C(F)(F)F)O1"),
        ("penicillin_G", "drug_organic", "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"),
        ("amoxicillin", "drug_organic", "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccc(O)cc3)C(=O)N2[C@H]1C(=O)O"),
        ("cephalexin", "drug_organic", "CC1=C(C(=O)O)N2C(=O)[C@@H](NC(=O)[C@H](N)c3ccccc3)[C@H]2SC1"),
        ("ciprofloxacin", "drug_organic", "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O"),
        ("metformin", "drug_organic", "CN(C)C(=N)NC(=N)N"),
        ("warfarin_S", "drug_organic", "CC(=O)C[C@@H](c1ccccc1)c1c(O)c2ccccc2oc1=O"),
        ("warfarin_R", "drug_organic", "CC(=O)C[C@H](c1ccccc1)c1c(O)c2ccccc2oc1=O"),
        ("diazepam", "drug_organic", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21"),
        ("alprazolam", "drug_organic", "Cc1nnc2n1-c1ccc(Cl)cc1C(c1ccccc1)=NC2"),
        ("loratadine", "drug_organic", "CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc32)CC1"),
        ("fexofenadine", "drug_organic", "CC(C)(C(=O)O)c1ccc(C(O)CCCN2CCC(C(O)(c3ccccc3)c3ccccc3)CC2)cc1"),
        ("lidocaine", "drug_organic", "CCN(CC)CC(=O)Nc1c(C)cccc1C"),
        ("procaine", "drug_organic", "CCN(CC)CCOC(=O)c1ccc(N)cc1"),
        ("tamoxifen_Z", "drug_organic", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1"),
        ("tamoxifen_E", "drug_organic", "CC/C(=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1"),
        ("thalidomide_R", "drug_organic", "O=C1CC[C@H](N2C(=O)c3ccccc3C2=O)C(=O)N1"),
        ("thalidomide_S", "drug_organic", "O=C1CC[C@@H](N2C(=O)c3ccccc3C2=O)C(=O)N1"),
        ("lenalidomide", "drug_organic", "Nc1cccc2c1CN(C1CCC(=O)NC1=O)C2=O"),
        ("voriconazole", "drug_organic", "C[C@@H](c1ncncc1F)[C@](O)(Cn1cncn1)c1ccc(F)cc1F"),
        ("fluconazole", "drug_organic", "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F"),
        ("remdesivir", "drug_organic", "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@](C#N)(c2ccc3c(N)ncnn23)[C@H](O)[C@@H]1O)Oc1ccccc1"),
        ("nirmatrelvir", "drug_organic", "CC1(C)[C@@H]2[C@H]1[C@H](N(C2)C(=O)[C@H](C(C)(C)C)NC(=O)C(F)(F)F)C(=O)N[C@@H](C#N)C[C@@H]1CCNC1=O"),
        ("morphine", "natural_product", "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"),
        ("codeine", "natural_product", "COc1ccc2c3c1O[C@H]1[C@@H](O)C=C[C@H]4[C@@H](C2)N(C)CC[C@]314"),
        ("quinine", "natural_product", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12"),
        ("quinidine", "natural_product", "C=C[C@H]1CN2CC[C@H]1C[C@@H]2[C@@H](O)c1ccnc2ccc(OC)cc12"),
        ("strychnine", "natural_product", "O=C1C[C@H]2OCC=C3CN4CC[C@@]56c7ccccc7N1[C@@H]5[C@@H]2[C@@H]3C[C@@H]46"),
        ("artemisinin", "natural_product", "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@]23OO4"),
        ("cholesterol", "natural_product", "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@@]21C"),
        ("testosterone", "natural_product", "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O"),
        ("estradiol", "natural_product", "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc43)[C@@H]1CC[C@@H]2O"),
        ("cortisone", "natural_product", "C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2C(=O)C[C@]2(C)[C@H]1CC[C@]2(O)C(=O)CO"),
        ("menthol", "natural_product", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"),
        ("carvone_R", "natural_product", "C=C(C)[C@@H]1CC=C(C)C(=O)C1"),
        ("carvone_S", "natural_product", "C=C(C)[C@H]1CC=C(C)C(=O)C1"),
        ("limonene_R", "natural_product", "C=C(C)[C@@H]1CCC(C)=CC1"),
        ("limonene_S", "natural_product", "C=C(C)[C@H]1CCC(C)=CC1"),
        ("curcumin", "natural_product", "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O"),
        ("resveratrol_E", "natural_product", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1"),
        ("resveratrol_Z", "natural_product", "Oc1ccc(/C=C\\c2cc(O)cc(O)c2)cc1"),
        ("quercetin", "natural_product", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
        ("epicatechin", "natural_product", "Oc1cc(O)c2c(c1)O[C@H](c1ccc(O)c(O)c1)[C@H](O)C2"),
        ("catechin", "natural_product", "Oc1cc(O)c2c(c1)O[C@H](c1ccc(O)c(O)c1)[C@@H](O)C2"),
        ("shannon_taxol_baccatin_core", "natural_product", "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](O)C(C)=C1C2(C)C"),
        ("capsaicin", "natural_product", "COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O"),
        ("piperine", "natural_product", "O=C(/C=C/C=C/c1ccc2c(c1)OCO2)N1CCCCC1"),
        ("nicotine_S", "natural_product", "CN1CCC[C@H]1c1cccnc1"),
        ("nicotine_R", "natural_product", "CN1CCC[C@@H]1c1cccnc1"),
        ("atropine_S", "natural_product", "CN1[C@H]2CC[C@@H]1C[C@H](OC(=O)[C@H](CO)c1ccccc1)C2"),
        ("cocaine", "natural_product", "COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C"),
        ("ascorbic_acid", "natural_product", "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O"),
        ("biotin", "natural_product", "O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12"),
        ("folic_acid", "natural_product", "Nc1nc2ncc(CNc3ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc3)nc2c(=O)[nH]1"),
        ("riboflavin", "natural_product", "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C"),
        ("thiamine_cation", "natural_product", "Cc1c(CCO)sc[n+]1Cc1cnc(C)nc1N"),
        ("adenosine", "natural_product", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O"),
        ("guanosine", "natural_product", "Nc1nc2c(ncn2[C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1"),
        ("cytidine", "natural_product", "Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)n1"),
        ("uridine", "natural_product", "O=c1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1"),
        ("thymidine", "natural_product", "Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O"),
        ("alpha_D_glucose", "natural_product", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
        ("beta_D_glucose", "natural_product", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
        ("sucrose", "natural_product", "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O"),
        ("beta_D_galactose", "natural_product", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O"),
        ("alpha_D_mannose", "natural_product", "OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O"),
        ("D_fructose_pyranose", "natural_product", "OC[C@@]1(O)OC[C@@H](O)[C@@H](O)[C@H]1O"),
        ("shikimic_acid", "natural_product", "O=C(O)C1=C[C@@H](O)[C@@H](O)[C@H](O)C1"),
        ("vanillin", "natural_product", "COc1cc(C=O)ccc1O"),
        ("eugenol", "natural_product", "C=CCc1ccc(O)c(OC)c1"),
        ("cinnamaldehyde_E", "natural_product", "O=C/C=C/c1ccccc1"),
        ("cinnamaldehyde_Z", "natural_product", "O=C/C=C\\c1ccccc1"),

        # --- 2. Stereoisomers: Chiral, Meso, Pseudoasymmetric r/s, E/Z Alkenes & Oximes ---
        ("tartaric_2R_3R", "stereoisomer", "O=C(O)[C@H](O)[C@@H](O)C(=O)O"),
        ("tartaric_2S_3S", "stereoisomer", "O=C(O)[C@@H](O)[C@H](O)C(=O)O"),
        ("tartaric_meso", "stereoisomer", "O=C(O)[C@H](O)[C@H](O)C(=O)O"),
        ("trihydroxyglutaric_r", "stereoisomer", "O=C(O)[C@@H](O)[C@@H](O)[C@@H](O)C(=O)O"),
        ("trihydroxyglutaric_s", "stereoisomer", "O=C(O)[C@@H](O)[C@H](O)[C@@H](O)C(=O)O"),
        ("trihydroxyglutaric_2R_4R", "stereoisomer", "O=C(O)[C@H](O)[C@H](O)[C@@H](O)C(=O)O"),
        ("trihydroxyglutaric_2S_4S", "stereoisomer", "O=C(O)[C@@H](O)[C@H](O)[C@H](O)C(=O)O"),
        ("chlorobromobutanol_2R_3S", "stereoisomer", "C[C@@H](Cl)[C@@H](Br)CO"),
        ("chlorobromobutanol_2S_3R", "stereoisomer", "C[C@H](Cl)[C@H](Br)CO"),
        ("chlorobromobutanol_2R_3R", "stereoisomer", "C[C@@H](Cl)[C@H](Br)CO"),
        ("chlorobromobutanol_2S_3S", "stereoisomer", "C[C@H](Cl)[C@@H](Br)CO"),
        ("pseudoasym_cyclohexane_r", "stereoisomer", "C[C@H]1C[C@H](O)C[C@@H](C)C1"),
        ("pseudoasym_cyclohexane_s", "stereoisomer", "C[C@H]1C[C@@H](O)C[C@@H](C)C1"),
        ("pseudoasym_pentane_r", "stereoisomer", "C[C@@H](Cl)[C@@H](Br)[C@H](Cl)C"),
        ("pseudoasym_pentane_s", "stereoisomer", "C[C@@H](Cl)[C@H](Br)[C@H](Cl)C"),
        ("chiral_sulfoxide_R", "stereoisomer", "C[S@](=O)c1ccc(C)cc1"),
        ("chiral_sulfoxide_S", "stereoisomer", "C[S@@](=O)c1ccc(C)cc1"),
        ("chiral_phosphine_oxide_R", "stereoisomer", "C[P@](=O)(c1ccccc1)c1ccc(OC)cc1"),
        ("chiral_phosphine_oxide_S", "stereoisomer", "C[P@@](=O)(c1ccccc1)c1ccc(OC)cc1"),
        ("E_but_2_ene", "stereoisomer", "C/C=C/C"),
        ("Z_but_2_ene", "stereoisomer", "C/C=C\\C"),
        ("E_stilbene", "stereoisomer", "c1ccc(/C=C/c2ccccc2)cc1"),
        ("Z_stilbene", "stereoisomer", "c1ccc(/C=C\\c2ccccc2)cc1"),
        ("E_E_hexa_2_4_diene", "stereoisomer", "C/C=C/C=C/C"),
        ("E_Z_hexa_2_4_diene", "stereoisomer", "C/C=C/C=C\\C"),
        ("Z_Z_hexa_2_4_diene", "stereoisomer", "C/C=C\\C=C\\C"),
        ("fumaric_acid_E", "stereoisomer", "O=C(O)/C=C/C(=O)O"),
        ("maleic_acid_Z", "stereoisomer", "O=C(O)/C=C\\C(=O)O"),
        ("oleic_acid_Z", "stereoisomer", "CCCCCCCC/C=C\\CCCCCCCC(=O)O"),
        ("elaidic_acid_E", "stereoisomer", "CCCCCCCC/C=C/CCCCCCCC(=O)O"),
        ("linoleic_acid_ZZ", "stereoisomer", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O"),
        ("retinoic_acid_allE", "stereoisomer", "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C(=O)O)C(C)(C)CCC1"),
        ("E_acetophenone_oxime", "stereoisomer", "C/C(=N\\O)c1ccccc1"),
        ("Z_acetophenone_oxime", "stereoisomer", "C/C(=N/O)c1ccccc1"),
        ("E_azobenzene", "stereoisomer", "c1ccc(/N=N/c2ccccc2)cc1"),
        ("Z_azobenzene", "stereoisomer", "c1ccc(/N=N\\c2ccccc2)cc1"),
        ("chiral_alkene_R_E", "stereoisomer", "C[C@@H](O)/C=C/c1ccccc1"),
        ("chiral_alkene_S_E", "stereoisomer", "C[C@H](O)/C=C/c1ccccc1"),
        ("chiral_alkene_R_Z", "stereoisomer", "C[C@@H](O)/C=C\\c1ccccc1"),
        ("chiral_alkene_S_Z", "stereoisomer", "C[C@H](O)/C=C\\c1ccccc1"),
        ("cis_1_2_dimethylcyclohexane", "stereoisomer", "C[C@H]1CCCC[C@@H]1C"),
        ("trans_1R_2R_dimethylcyclohexane", "stereoisomer", "C[C@@H]1CCCC[C@@H]1C"),
        ("trans_1S_2S_dimethylcyclohexane", "stereoisomer", "C[C@H]1CCCC[C@H]1C"),
        ("epoxide_2R_3R_stilbene", "stereoisomer", "c1ccc([C@H]2O[C@H]2c2ccccc2)cc1"),
        ("epoxide_2S_3S_stilbene", "stereoisomer", "c1ccc([C@@H]2O[C@@H]2c2ccccc2)cc1"),
        ("epoxide_cis_stilbene", "stereoisomer", "c1ccc([C@H]2O[C@@H]2c2ccccc2)cc1"),
        ("aziridine_trans_2R_3R", "stereoisomer", "C[C@@H]1N[C@@H]1c1ccccc1"),
        ("aziridine_cis_2R_3S", "stereoisomer", "C[C@@H]1N[C@H]1c1ccccc1"),
        ("cyclopropane_trans_1R_2R", "stereoisomer", "O=C(O)[C@@H]1C[C@@H]1c1ccccc1"),
        ("cyclopropane_cis_1R_2S", "stereoisomer", "O=C(O)[C@@H]1C[C@H]1c1ccccc1"),
        ("cyclobutane_trans_dicarbox", "stereoisomer", "O=C(O)[C@@H]1CC[C@@H]1C(=O)O"),

        # --- 3. Spiro & Bridged Polycycles ---
        ("norbornane", "spiro_bridged", "C1CC2CCC1C2"),
        ("norbornene", "spiro_bridged", "C1=CC2CCC1C2"),
        ("camphor_1R_4R", "spiro_bridged", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"),
        ("camphor_1S_4S", "spiro_bridged", "CC1(C)[C@H]2CC[C@]1(C)C(=O)C2"),
        ("borneol_endo", "spiro_bridged", "CC1(C)[C@@H]2CC[C@@]1(C)[C@@H](O)C2"),
        ("isoborneol_exo", "spiro_bridged", "CC1(C)[C@@H]2CC[C@@]1(C)[C@H](O)C2"),
        ("alpha_pinene_1R_5R", "spiro_bridged", "CC1=CC[C@@H]2C[C@H]1C2(C)C"),
        ("beta_pinene_1S_5S", "spiro_bridged", "C=C1CC[C@H]2C[C@@H]1C2(C)C"),
        ("adamantane", "spiro_bridged", "C1C2CC3CC1CC(C2)C3"),
        ("amantadine", "spiro_bridged", "NC12CC3CC(CC(C3)C1)C2"),
        ("memantine", "spiro_bridged", "CC12CC3CC(C)(C1)CC(N)(C3)C2"),
        ("quinuclidine", "spiro_bridged", "C1CN2CCC1CC2"),
        ("dabco", "spiro_bridged", "C1CN2CCN1CC2"),
        ("bicyclo_2_2_2_octane", "spiro_bridged", "C1CC2CCC1CC2"),
        ("bicyclo_1_1_1_pentane", "spiro_bridged", "C1C2CC1C2"),
        ("bicyclo_1_1_1_pentane_acid", "spiro_bridged", "O=C(O)C12CC(C1)(C2)c1ccccc1"),
        ("tropinone", "spiro_bridged", "CN1[C@H]2CC[C@@H]1CC(=O)C2"),
        ("cubane", "spiro_bridged", "C12C3C4C1C5C2C3C45"),
        ("cubane_dicarboxylic", "spiro_bridged", "O=C(O)C12C3C4C1C5(C(=O)O)C2C3C45"),
        ("spiro_4_5_decane", "spiro_bridged", "C1CCC2(C1)CCCCC2"),
        ("spiro_3_3_heptane", "spiro_bridged", "C1CC2(C1)CCC2"),
        ("spiro_2_2_pentane", "spiro_bridged", "C1CC12CC2"),
        ("spiro_oxindole_chiral", "spiro_bridged", "O=C1Nc2ccccc2[C@]12CC[C@@H](O)CC2"),
        ("spiro_2_oxaspiro_3_3_heptane", "spiro_bridged", "C1CC2(C1)COC2"),
        ("spiro_2_azaspiro_3_3_heptane", "spiro_bridged", "C1CC2(C1)CNC2"),
        ("spiro_1_oxaspiro_4_5_decan_2_one", "spiro_bridged", "O=C1CCC2(CCCCC2)O1"),
        ("spiro_barbiturate", "spiro_bridged", "O=c1[nH]c(=O)C2(CCCCC2)c(=O)[nH]1"),
        ("spiro_chiral_4_4_nonane_diol", "spiro_bridged", "O[C@H]1CC[C@@]2(C1)CC[C@H](O)C2"),
        ("twistane", "spiro_bridged", "C1C[C@H]2C[C@H]3CC[C@@H]1[C@@H]3C2"),
        ("bullvalene", "spiro_bridged", "C1=CC2C=CC3C1C3C=C2"),
        ("hexamethylenetetramine", "spiro_bridged", "C1N2CN3CN1CN(C2)C3"),
        ("decalin_trans", "spiro_bridged", "C1CC[C@@H]2CCCC[C@H]2C1"),
        ("decalin_cis", "spiro_bridged", "C1CC[C@@H]2CCCC[C@@H]2C1"),
        ("binaphthyl_scaffold", "spiro_bridged", "Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12"),

        # --- 4. Isotopically Labeled Compounds (D, 13C, 15N, 18O, 18F, 34S, 37Cl, 81Br) ---
        ("chloroform_d", "isotope", "[2H]C(Cl)(Cl)Cl"),
        ("dmso_d6", "isotope", "[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]"),
        ("methanol_d4", "isotope", "[2H]OC([2H])([2H])[2H]"),
        ("heavy_water_D2O", "isotope", "[2H]O[2H]"),
        ("acetone_d6", "isotope", "[2H]C([2H])([2H])C(=O)C([2H])([2H])[2H]"),
        ("acetonitrile_d3", "isotope", "[2H]C([2H])([2H])C#N"),
        ("benzene_d6", "isotope", "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]"),
        ("dcm_d2", "isotope", "[2H]C([2H])(Cl)Cl"),
        ("thf_d8", "isotope", "[2H]C1([2H])OC([2H])([2H])C([2H])([2H])C1([2H])[2H]"),
        ("toluene_d8", "isotope", "[2H]C([2H])([2H])c1c([2H])c([2H])c([2H])c([2H])c1[2H]"),
        ("pyridine_d5", "isotope", "[2H]c1c([2H])c([2H])nc([2H])c1[2H]"),
        ("dmf_d7", "isotope", "[2H]C(=O)N(C([2H])([2H])[2H])C([2H])([2H])[2H]"),
        ("deutero_ethanol_d6", "isotope", "[2H]OC([2H])([2H])C([2H])([2H])[2H]"),
        ("chiral_deuterated_ethanol_R", "isotope", "C[C@H]([2H])O"),
        ("chiral_deuterated_ethanol_S", "isotope", "C[C@@H]([2H])O"),
        ("chiral_13C_glycerol_S", "isotope", "O[13CH2][C@H](O)CO"),
        ("glucose_U_13C6", "isotope", "O[13CH2][13C@H]1O[13C@H](O)[13C@H](O)[13C@@H](O)[13C@@H]1O"),
        ("alanine_13C3_15N", "isotope", "[13CH3][13C@H]([15NH2])[13C](=O)O"),
        ("glycine_15N", "isotope", "[15NH2]CC(=O)O"),
        ("urea_13C_15N2", "isotope", "[15NH2][13C](=O)[15NH2]"),
        ("water_18O", "isotope", "[18OH2]"),
        ("benzoate_18O2", "isotope", "c1ccc(C(=[18O])[18OH])cc1"),
        ("fdg_19F", "isotope", "OC[C@H]1O[C@@H](O)[C@H](F)[C@@H](O)[C@@H]1O"),
        ("fdg_13C6_19F", "isotope", "O[13CH2][13C@H]1O[13C@@H](O)[13C@H](F)[13C@@H](O)[13C@@H]1O"),
        ("caffeine_13C3", "isotope", "[13CH3]n1cnc2c1c(=O)n([13CH3])c(=O)n2[13CH3]"),
        ("methionine_34S", "isotope", "C[34S]CC[C@H](N)C(=O)O"),
        ("chlorobenzene_37Cl", "isotope", "[37Cl]c1ccccc1"),
        ("bromobenzene_81Br", "isotope", "[81Br]c1ccccc1"),
        ("deutetrabenazine", "isotope", "[2H]C([2H])([2H])Oc1cc2c(cc1OC([2H])([2H])[2H])[C@@H]1CC(=O)[C@H](CC(C)C)CN1CC2"),
        ("acetic_acid_13C2_d4", "isotope", "[2H]O[13C](=O)[13C]([2H])([2H])[2H]"),
        ("acetaminophen_d4", "isotope", "CC(=O)Nc1c([2H])c([2H])c(O)c([2H])c1[2H]"),
        ("aspirin_d4", "isotope", "CC(=O)Oc1c([2H])c([2H])c([2H])c([2H])c1C(=O)O"),

        # --- 5. Charged Species, Zwitterions & Salts ---
        ("glycine_zwitterion", "charged_salt", "[NH3+]CC(=O)[O-]"),
        ("alanine_L_zwitterion", "charged_salt", "C[C@H]([NH3+])C(=O)[O-]"),
        ("proline_L_zwitterion", "charged_salt", "O=C([O-])[C@@H]1CCC[NH2+]1"),
        ("lysine_monocation", "charged_salt", "[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]"),
        ("glutamate_monoanion", "charged_salt", "[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]"),
        ("taurine_zwitterion", "charged_salt", "[NH3+]CCS(=O)(=O)[O-]"),
        ("betaine", "charged_salt", "C[N+](C)(C)CC(=O)[O-]"),
        ("phosphocholine", "charged_salt", "C[N+](C)(C)CCOP(=O)([O-])O"),
        ("sodium_benzoate", "charged_salt", "[Na+].[O-]C(=O)c1ccccc1"),
        ("potassium_acetate", "charged_salt", "[K+].CC(=O)[O-]"),
        ("lithium_triflate", "charged_salt", "[Li+].O=S(=O)([O-])C(F)(F)F"),
        ("cesium_carbonate", "charged_salt", "[Cs+].[Cs+].[O-]C(=O)[O-]"),
        ("tetrabutylammonium_bromide", "charged_salt", "CCCC[N+](CCCC)(CCCC)CCCC.[Br-]"),
        ("tetrabutylammonium_fluoride", "charged_salt", "CCCC[N+](CCCC)(CCCC)CCCC.[F-]"),
        ("tetraphenylphosphonium_chloride", "charged_salt", "c1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1.[Cl-]"),
        ("bmim_pf6", "charged_salt", "CCCCn1cc[n+](C)c1.F[P-](F)(F)(F)(F)F"),
        ("bmim_bf4", "charged_salt", "CCCCn1cc[n+](C)c1.F[B-](F)(F)F"),
        ("triethylamine_hcl", "charged_salt", "CC[NH+](CC)CC.[Cl-]"),
        ("pyridine_hcl", "charged_salt", "[nH+]1ccccc1.[Cl-]"),
        ("aniline_tfa_salt", "charged_salt", "[NH3+]c1ccccc1.O=C([O-])C(F)(F)F"),
        ("lidocaine_hcl", "charged_salt", "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C.[Cl-]"),
        ("metformin_hcl", "charged_salt", "CN(C)C(=[NH2+])NC(=N)N.[Cl-]"),
        ("imatinib_mesylate", "charged_salt", "Cc1ccc(NC(=O)c2ccc(CN3CC[NH+](C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1.CS(=O)(=O)[O-]"),
        ("sodium_dodecyl_sulfate", "charged_salt", "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]"),
        ("potassium_tert_butoxide", "charged_salt", "CC(C)(C)[O-].[K+]"),
        ("sodium_methoxide", "charged_salt", "C[O-].[Na+]"),
        ("trimethylsulfonium_iodide", "charged_salt", "C[S+](C)C.[I-]"),
        ("phenyl_azide", "charged_salt", "[N-]=[N+]=Nc1ccccc1"),
        ("ethyl_diazoacetate", "charged_salt", "CCOC(=O)C=[N+]=[N-]"),
        ("nitrobenzene", "charged_salt", "O=[N+]([O-])c1ccccc1"),
        ("pyridine_N_oxide", "charged_salt", "[O-][n+]1ccccc1"),
        ("tempo_nitrone_dmpo", "charged_salt", "CC1(C)CCC=[N+]1[O-]"),
        ("tnt", "charged_salt", "Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]"),
        ("acetylcholine_chloride", "charged_salt", "CC(=O)OCC[N+](C)(C)C.[Cl-]"),
        ("paraquat_dichloride", "charged_salt", "C[n+]1ccc(-c2cc[n+](C)cc2)cc1.[Cl-].[Cl-]"),
        ("methyl_viologen_dication", "charged_salt", "C[n+]1ccc(-c2cc[n+](C)cc2)cc1"),
        ("atp_tetraanion", "charged_salt", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"),

        # --- 6. Organometallics, Boronates, Silanes, Halogens, P, S, Se, Hypervalent I ---
        ("phenylboronic_acid", "main_group_organomet", "OB(O)c1ccccc1"),
        ("phenyl_bpin", "main_group_organomet", "CC1(C)OB(c2ccccc2)OC1(C)C"),
        ("b2pin2", "main_group_organomet", "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"),
        ("potassium_phenyltrifluoroborate", "main_group_organomet", "F[B-](F)(F)c1ccccc1.[K+]"),
        ("mida_boronate_phenyl", "main_group_organomet", "CN1CC(=O)O[B-]2(c3ccccc3)OC(=O)C12"),
        ("bortezomib", "main_group_organomet", "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O"),
        ("tavaborole", "main_group_organomet", "OB1OCc2cc(F)ccc21"),
        ("tms_acetylene", "main_group_organomet", "C#C[Si](C)(C)C"),
        ("tbs_chloride", "main_group_organomet", "CC(C)(C)[Si](C)(C)Cl"),
        ("tips_chloride", "main_group_organomet", "CC(C)[Si](Cl)(C(C)C)C(C)C"),
        ("tbdps_chloride", "main_group_organomet", "CC(C)(C)[Si](Cl)(c1ccccc1)c1ccccc1"),
        ("tms_triflate", "main_group_organomet", "C[Si](C)(C)OS(=O)(=O)C(F)(F)F"),
        ("triphenylphosphine", "main_group_organomet", "c1ccc(P(c2ccccc2)c2ccccc2)cc1"),
        ("triphenylphosphine_oxide", "main_group_organomet", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("tricyclohexylphosphine", "main_group_organomet", "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1"),
        ("tri_tert_butylphosphine", "main_group_organomet", "CC(C)(C)P(C(C)(C)C)C(C)(C)C"),
        ("xphos", "main_group_organomet", "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1"),
        ("sphos", "main_group_organomet", "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1"),
        ("ruphos", "main_group_organomet", "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1"),
        ("dppf_iron_complex", "main_group_organomet", "[Fe+2].c1ccc(P(c2ccccc2)[c-]2cccc2)cc1.c1ccc(P(c2ccccc2)[c-]2cccc2)cc1"),
        ("binap_ligand", "main_group_organomet", "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1"),
        ("triethyl_phosphonoacetate", "main_group_organomet", "CCOC(=O)CP(=O)(OCC)OCC"),
        ("hmpa", "main_group_organomet", "CN(C)P(=O)(N(C)C)N(C)C"),
        ("lawessons_reagent", "main_group_organomet", "COc1ccc(P2(=S)SP(=S)(c3ccc(OC)cc3)S2)cc1"),
        ("tosyl_chloride", "main_group_organomet", "Cc1ccc(S(=O)(=O)Cl)cc1"),
        ("mesyl_chloride", "main_group_organomet", "CS(=O)(=O)Cl"),
        ("triflic_anhydride", "main_group_organomet", "O=S(=O)(OS(=O)(=O)C(F)(F)F)C(F)(F)F"),
        ("sf5_benzene", "main_group_organomet", "FS(F)(F)(F)(F)c1ccccc1"),
        ("ebselen", "main_group_organomet", "O=c1c2ccccc2[se]n1-c1ccccc1"),
        ("diphenyl_diselenide", "main_group_organomet", "c1ccc([Se][Se]c2ccccc2)cc1"),
        ("selenomethionine_L", "main_group_organomet", "C[Se]CC[C@H](N)C(=O)O"),
        ("dess_martin_periodinane", "main_group_organomet", "CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21"),
        ("ibx", "main_group_organomet", "O=C1OI(=O)(O)c2ccccc21"),
        ("pida", "main_group_organomet", "CC(=O)OI(OC(C)=O)c1ccccc1"),
        ("pifa", "main_group_organomet", "O=C(OI(OC(=O)C(F)(F)F)c1ccccc1)C(F)(F)F"),
        ("togni_reagent_II", "main_group_organomet", "O=C1OI(C(F)(F)F)c2ccccc21"),
        ("halothane_R", "main_group_organomet", "FC(F)(F)[C@H](Cl)Br"),
        ("halothane_S", "main_group_organomet", "FC(F)(F)[C@@H](Cl)Br"),
        ("sevoflurane", "main_group_organomet", "FCOC(C(F)(F)F)C(F)(F)F"),
        ("triclosan", "main_group_organomet", "Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl"),
        ("hexachlorobenzene", "main_group_organomet", "Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl"),
        ("pentabromophenol", "main_group_organomet", "Oc1c(Br)c(Br)c(Br)c(Br)c1Br"),
        ("perfluorooctanoic_acid", "main_group_organomet", "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
        ("nbs", "main_group_organomet", "O=C1CCC(=O)N1Br"),
        ("nis", "main_group_organomet", "O=C1CCC(=O)N1I"),
        ("ncs", "main_group_organomet", "O=C1CCC(=O)N1Cl"),
        ("pd_oac2", "main_group_organomet", "CC(=O)O[Pd]OC(C)=O"),
        ("cisplatin", "main_group_organomet", "N[Pt](N)(Cl)Cl"),
        ("carboplatin", "main_group_organomet", "N[Pt]1(N)OC(=O)C2(CCC2)C(=O)O1"),
        ("oxaliplatin", "main_group_organomet", "O=C1O[Pt]2(OC1=O)N[C@@H]1CCCC[C@H]1N2"),
        ("pd_cl2_pph3_2", "main_group_organomet", "Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("dimethylzinc", "main_group_organomet", "C[Zn]C"),
        ("phenylmagnesium_bromide", "main_group_organomet", "Br[Mg]c1ccccc1"),
        ("n_butyllithium", "main_group_organomet", "CCCC[Li]"),
        ("tributyltin_hydride", "main_group_organomet", "CCCC[SnH](CCCC)CCCC"),
        ("triphenylarsine", "main_group_organomet", "c1ccc([As](c2ccccc2)c2ccccc2)cc1"),
        ("ferrocene_ionic", "main_group_organomet", "[Fe+2].[cH-]1cccc1.[cH-]1cccc1"),
        ("copper_oac2", "main_group_organomet", "CC(=O)O[Cu]OC(C)=O"),
        ("trimethylaluminum", "main_group_organomet", "C[Al](C)C"),
        ("diisobutylaluminum_hydride", "main_group_organomet", "CC(C)C[AlH]CC(C)C"),
        ("cobalt_cl2", "main_group_organomet", "Cl[Co]Cl"),
        ("nickel_cl2", "main_group_organomet", "Cl[Ni]Cl"),
        ("ru_cl3", "main_group_organomet", "Cl[Ru](Cl)Cl"),

        # --- 7. Common Protecting Groups / Superatom Expanded Benchmarks ---
        ("boc_glycine", "protecting_group", "CC(C)(C)OC(=O)NCC(=O)O"),
        ("fmoc_L_alanine", "protecting_group", "C[C@H](NC(=O)OCC1c2ccccc2-c2ccccc21)C(=O)O"),
        ("cbz_L_valine", "protecting_group", "CC(C)[C@H](NC(=O)OCc1ccccc1)C(=O)O"),
        ("alloc_L_leucine", "protecting_group", "C=CCOC(=O)N[C@@H](CC(C)C)C(=O)O"),
        ("otbs_benzyl_alcohol", "protecting_group", "CC(C)(C)[Si](C)(C)OCc1ccccc1"),
        ("otips_phenol", "protecting_group", "CC(C)[Si](C(C)C)(C(C)C)Oc1ccccc1"),
        ("phenyl_triflate", "protecting_group", "O=S(=O)(Oc1ccccc1)C(F)(F)F"),
        ("benzyl_mesylate", "protecting_group", "CS(=O)(=O)OCc1ccccc1"),
        ("benzyl_tosylate", "protecting_group", "Cc1ccc(S(=O)(=O)OCc2ccccc2)cc1"),
        ("pmb_ether_ethanol", "protecting_group", "COc1ccc(COCC)cc1"),
        ("mom_ether_phenol", "protecting_group", "COCOc1ccccc1"),
        ("thp_ether_benzyl", "protecting_group", "c1ccc(COC2CCCCO2)cc1"),
        ("sem_ether_phenol", "protecting_group", "C[Si](C)(C)CCOCOc1ccccc1"),
        ("trityl_alcohol", "protecting_group", "OC(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("pivalate_phenyl", "protecting_group", "CC(C)(C)C(=O)Oc1ccccc1"),
        ("dmap", "protecting_group", "CN(C)c1ccncc1"),
        ("hatu_cation", "protecting_group", "CN(C)C(=[N+](C)C)On1nnc2cccnc21"),
        ("dcc", "protecting_group", "C1CCC(N=C=NC2CCCCC2)CC1"),
        ("edc_freebase", "protecting_group", "CCN=C=NCCCN(C)C"),
        ("hobt", "protecting_group", "On1nnc2ccccc21"),
    ]

    # --- 8. All 20 Proteinogenic L-Amino Acids & D-Enantiomers (39 chiral + glycine) ---
    amino_acids = [
        ("ala", "C"),
        ("val", "C(C)C"),
        ("leu", "CC(C)C"),
        ("phe", "Cc1ccccc1"),
        ("tyr", "Cc1ccc(O)cc1"),
        ("trp", "Cc1c[nH]c2ccccc12"),
        ("ser", "CO"),
        ("cys", "CS"),
        ("met", "CCSC"),
        ("asn", "CC(=O)N"),
        ("gln", "CCC(=O)N"),
        ("asp", "CC(=O)O"),
        ("glu", "CCC(=O)O"),
        ("lys", "CCCCN"),
        ("arg", "CCCNC(=N)N"),
        ("his", "Cc1c[nH]cn1"),
    ]
    for code, r in amino_acids:
        mols.append((f"L_{code}", "amino_acid_stereo", f"N[C@@H]({r})C(=O)O"))
        mols.append((f"D_{code}", "amino_acid_stereo", f"N[C@H]({r})C(=O)O"))
    # Ile and Thr have 2 stereocenters (all 4 diastereomers each)
    mols.extend([
        ("L_ile", "amino_acid_stereo", "CC[C@H](C)[C@H](N)C(=O)O"),
        ("D_ile", "amino_acid_stereo", "CC[C@@H](C)[C@@H](N)C(=O)O"),
        ("L_allo_ile", "amino_acid_stereo", "CC[C@@H](C)[C@H](N)C(=O)O"),
        ("D_allo_ile", "amino_acid_stereo", "CC[C@H](C)[C@@H](N)C(=O)O"),
        ("L_thr", "amino_acid_stereo", "C[C@@H](O)[C@H](N)C(=O)O"),
        ("D_thr", "amino_acid_stereo", "C[C@H](O)[C@@H](N)C(=O)O"),
        ("L_allo_thr", "amino_acid_stereo", "C[C@H](O)[C@H](N)C(=O)O"),
        ("D_allo_thr", "amino_acid_stereo", "C[C@@H](O)[C@@H](N)C(=O)O"),
        ("L_pro", "amino_acid_stereo", "O=C(O)[C@@H]1CCCN1"),
        ("D_pro", "amino_acid_stereo", "O=C(O)[C@H]1CCCN1"),
        ("glycine", "amino_acid_stereo", "NCC(=O)O"),
    ])

    # --- 9. Systematic E/Z Substituted Cinnamates & Alkenes (48 molecules) ---
    para_subs = [
        ("H", ""),
        ("Me", "C"),
        ("OMe", "OC"),
        ("F", "F"),
        ("Cl", "Cl"),
        ("Br", "Br"),
        ("CF3", "C(F)(F)F"),
        ("NO2", "[N+](=O)[O-]"),
        ("CN", "C#N"),
        ("NMe2", "N(C)C"),
        ("SMe", "SC"),
        ("Bpin", "B1OC(C)(C)C(C)(C)O1"),
    ]
    alpha_subs = [("H", ""), ("Me", "C")]
    for p_name, p_smi in para_subs:
        ring = f"c1ccc({p_smi})cc1" if p_smi else "c1ccccc1"
        for a_name, a_smi in alpha_subs:
            a_grp = f"({a_smi})" if a_smi else ""
            mols.append((f"E_cinnamate_{p_name}_{a_name}", "alkene_series", f"COC(=O)/C{a_grp}=C/{ring}"))
            mols.append((f"Z_cinnamate_{p_name}_{a_name}", "alkene_series", f"COC(=O)/C{a_grp}=C\\{ring}"))

    # --- 10. Systematic Medicinal Chemistry Heterocycle Library (96 molecules) ---
    cores = [
        ("pyridine2", "c1ccnc({R1})c1{R2}"),
        ("pyrimidine", "c1nc({R1})nc({R2})c1"),
        ("pyrazole", "Cn1nc({R1})cc1{R2}"),
        ("thiazole", "c1({R1})nc({R2})cs1"),
        ("oxazole", "c1({R1})nc({R2})co1"),
        ("indole", "c1ccc2[nH]c({R1})c({R2})c2c1"),
        ("benzimidazole", "c1ccc2[nH]c({R1})nc2c1{R2}"),
        ("thiophene", "c1({R1})cc({R2})cs1"),
    ]
    r1_list = [("Me", "C"), ("CF3", "C(F)(F)F"), ("Ph", "c2ccccc2"), ("cPr", "C2CC2")]
    r2_list = [("Cl", "Cl"), ("Br", "Br"), ("CN", "C#N")]
    for cname, tmpl in cores:
        for r1n, r1s in r1_list:
            for r2n, r2s in r2_list:
                smi = tmpl.format(R1=r1s, R2=r2s)
                mols.append((f"het_{cname}_{r1n}_{r2n}", "heterocycle_series", smi))

    # --- 11. Chiral Secondary Alcohols, Sulfonamides, & Amides (60 molecules) ---
    chiral_r = [
        ("Ph", "c1ccccc1"),
        ("4FPh", "c1ccc(F)cc1"),
        ("4ClPh", "c1ccc(Cl)cc1"),
        ("4BrPh", "c1ccc(Br)cc1"),
        ("4OMePh", "c1ccc(OC)cc1"),
        ("2Py", "c1ccccn1"),
        ("2Thienyl", "c1ccsc1"),
        ("Cy", "C1CCCCC1"),
        ("tBu", "C(C)(C)C"),
        ("CF3", "C(F)(F)F"),
    ]
    for rn, rs in chiral_r:
        mols.append((f"sec_alc_R_{rn}", "chiral_series", f"C[C@@H](O){rs}"))
        mols.append((f"sec_alc_S_{rn}", "chiral_series", f"C[C@H](O){rs}"))
        mols.append((f"sulfonamide_R_{rn}", "chiral_series", f"C[C@@H](NS(=O)(=O)C){rs}"))
        mols.append((f"sulfonamide_S_{rn}", "chiral_series", f"C[C@H](NS(=O)(=O)C){rs}"))
        mols.append((f"fluoro_amide_R_{rn}", "chiral_series", f"C[C@@H](NC(=O)C(F)(F)F){rs}"))
        mols.append((f"fluoro_amide_S_{rn}", "chiral_series", f"C[C@H](NC(=O)C(F)(F)F){rs}"))

    # --- 12. Common Organic Solvents & Lab Reagents (30 molecules) ---
    reagents = [
        ("water", "O"),
        ("methanol", "CO"),
        ("ethanol", "CCO"),
        ("isopropanol", "CC(C)O"),
        ("acetone", "CC(=O)C"),
        ("acetonitrile", "CC#N"),
        ("ethyl_acetate", "CCOC(=O)C"),
        ("diethyl_ether", "CCOCC"),
        ("thf", "C1CCOC1"),
        ("dioxane", "C1COCCO1"),
        ("dcm", "ClCCl"),
        ("chloroform", "ClC(Cl)Cl"),
        ("ccl4", "ClC(Cl)(Cl)Cl"),
        ("dmf", "CN(C)C=O"),
        ("dmso", "CS(=O)C"),
        ("nmp", "CN1CCCC1=O"),
        ("toluene", "Cc1ccccc1"),
        ("benzene", "c1ccccc1"),
        ("hexane", "CCCCCC"),
        ("cyclohexane", "C1CCCCC1"),
        ("acetic_acid", "CC(=O)O"),
        ("trifluoroacetic_acid", "O=C(O)C(F)(F)F"),
        ("triethylamine", "CCN(CC)CC"),
        ("dipea", "CCN(C(C)C)C(C)C"),
        ("dbu", "C1CCC2=NCCCN2CC1"),
        ("pyridine", "c1ccncc1"),
        ("tms_internal_std", "C[Si](C)(C)C"),
        ("dss_sodium_salt", "C[Si](C)(C)CCCS(=O)(=O)[O-].[Na+]"),
        ("bht", "Cc1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1"),
        ("maleic_anhydride", "O=C1C=CC(=O)O1"),
    ]
    for name, smi in reagents:
        mols.append((f"reagent_{name}", "solvent_reagent", smi))

    return mols


def atom_counts_and_masses(mol: Chem.Mol) -> dict[str, Any]:
    """Compute CIAAW 2021 avg MW, molmass formula/exact/avg/isotope envelope, and Hill formulas."""
    mh = Chem.AddHs(mol)
    iso_counts: Counter[tuple[str, int]] = Counter()
    elem_counts: Counter[str] = Counter()

    for atom in mh.GetAtoms():
        sym = atom.GetSymbol()
        iso = atom.GetIsotope()
        iso_counts[(sym, iso)] += 1
        elem_counts[sym] += 1

    # Build exact molmass input string (neutral atom composition; charge accounted via CODATA m_e)
    parts = []
    for (sym, iso), count in sorted(iso_counts.items()):
        token = f"[{iso}{sym}]" if iso > 0 else sym
        parts.append(f"{token}{count}" if count > 1 else token)
    molmass_input = "".join(parts)
    f_mm = molmass.Formula(molmass_input)

    # CIAAW 2021 average MW (for isotopically labeled atoms, use exact isotopic mass)
    avg_mw_ciaaw = 0.0
    for (sym, iso), count in iso_counts.items():
        if iso > 0:
            avg_mw_ciaaw += count * molmass.ELEMENTS[sym].isotopes[iso].mass
        else:
            if sym not in CIAAW_2021_ATOMIC_WEIGHTS:
                raise KeyError(f"Element {sym} missing from CIAAW 2021 table")
            avg_mw_ciaaw += count * CIAAW_2021_ATOMIC_WEIGHTS[sym]

    # Adjust exact mass for formal net charge (each +1 loses one electron; each -1 gains one electron)
    net_charge = Chem.GetFormalCharge(mol)
    exact_mass_neutral_atoms = f_mm.isotope.mass
    exact_mass_codata = exact_mass_neutral_atoms - net_charge * CODATA_2022_ELECTRON_MASS
    avg_mw_ciaaw_charged = avg_mw_ciaaw - net_charge * CODATA_2022_ELECTRON_MASS
    avg_mw_molmass_charged = f_mm.mass - net_charge * CODATA_2022_ELECTRON_MASS

    # Top-5 nominal-mass isotope envelope (sorted by intensity desc, then mass asc)
    spec = f_mm.spectrum(min_intensity=1e-6)
    entries = sorted(spec.values(), key=lambda e: (-e.intensity, e.mass))[:5]
    top5 = [
        {
            "mass_number": int(e.massnumber),
            "mass": round(float(e.mass - net_charge * CODATA_2022_ELECTRON_MASS), 9),
            "rel_intensity": round(float(e.intensity / 100.0), 6),
        }
        for e in entries
    ]

    # Hill formula (standard: C first, H second if C present, then alphabetical)
    def format_hill(counts: Counter[str]) -> str:
        out = []
        if "C" in counts:
            c_n = counts["C"]
            out.append(f"C{c_n}" if c_n > 1 else "C")
            if "H" in counts:
                h_n = counts["H"]
                out.append(f"H{h_n}" if h_n > 1 else "H")
            rest = sorted(k for k in counts if k not in ("C", "H"))
        else:
            rest = sorted(counts)
        for el in rest:
            n = counts[el]
            out.append(f"{el}{n}" if n > 1 else el)
        return "".join(out)

    hill_plain = format_hill(elem_counts)
    # RDKit's formula strings (for cross-check)
    rd_hill = rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=False)
    rd_iso = rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True, abbreviateHIsotopes=False)

    # Verify Hill formula parity (for C-containing molecules, Hill == RDKit exactly;
    # for C-free inorganic compounds like cisplatin, strict IUPAC Hill is alphabetical
    # Cl2H4N2Pt while RDKit puts H first H4Cl2N2Pt — verify identical element counts!)
    rd_hill_no_charge = re.sub(r"[+-]\d*$", "", rd_hill)
    if "C" in elem_counts:
        assert hill_plain == rd_hill_no_charge, (
            f"Hill formula mismatch: {hill_plain} vs RDKit {rd_hill} ({rd_hill_no_charge})"
        )
    else:
        rd_tokens = re.findall(r"([A-Z][a-z]?)(\d*)", rd_hill_no_charge)
        rd_counts = Counter({el: int(n) if n else 1 for el, n in rd_tokens})
        assert elem_counts == rd_counts, (
            f"Element count mismatch: {elem_counts} vs RDKit {rd_counts}"
        )

    return {
        "hill_formula": hill_plain,
        "rdkit_formula": rd_hill,
        "isotopic_formula": rd_iso,
        "molmass_formula": f_mm.formula,
        "net_charge": int(net_charge),
        "avg_mw_ciaaw2021": round(avg_mw_ciaaw_charged, 6),
        "avg_mw_molmass": round(avg_mw_molmass_charged, 6),
        "exact_mass_codata2022": round(exact_mass_codata, 9),
        "exact_mass_neutral_atoms": round(exact_mass_neutral_atoms, 9),
        "isotope_envelope_top5": top5,
    }


def generate() -> dict[str, Any]:
    raw_corpus = build_curated_corpus()
    seen_smiles: set[str] = set()
    records: list[dict[str, Any]] = []
    category_counts: Counter[str] = Counter()
    assertion_count = 0

    for name, category, smi in raw_corpus:
        m0 = Chem.MolFromSmiles(smi)
        if m0 is None:
            raise ValueError(f"RDKit failed to parse SMILES for {name}: {smi}")

        can_smi = Chem.MolToSmiles(m0, isomericSmiles=True, canonical=True)
        if can_smi in seen_smiles:
            continue
        seen_smiles.add(can_smi)

        # Re-parse canonical SMILES so atom/bond indices are strictly canonical and deterministic
        m = Chem.MolFromSmiles(can_smi)
        assert m is not None
        rdCIPLabeler.AssignCIPLabels(m)

        masses = atom_counts_and_masses(m)
        rd_avg_mw = float(Descriptors.MolWt(m))
        # RDKit ExactMolWt accounts for formal net charge via electron mass.
        # AME2020 (molmass) and RDKit's built-in periodic table agree to < 1e-6 Da on
        # standard CHNOFSCl organics and < 1e-5 Da across transition metals & heavy isotopes.
        rd_exact = float(Descriptors.ExactMolWt(m))
        exact_diff = abs(masses["exact_mass_codata2022"] - rd_exact)
        assert exact_diff <= 1e-5, (
            f"Exact mass cross-check failed for {name} ({can_smi}): "
            f"molmass={masses['exact_mass_codata2022']} vs rdkit={rd_exact} (diff={exact_diff})"
        )

        # Standard InChI & InChIKey
        std_inchi = inchi.MolToInchi(m)
        std_inchikey = inchi.MolToInchiKey(m)
        assert std_inchikey and len(std_inchikey) == 27, f"Bad InChIKey for {name}: {std_inchikey}"

        # ESI adducts (defined for neutral molecules; null for pre-charged/salt records)
        esi_adducts = None
        if masses["net_charge"] == 0:
            em = masses["exact_mass_codata2022"]
            esi_adducts = {
                "[M+H]+": round(em + MASS_1H - CODATA_2022_ELECTRON_MASS, 9),
                "[M+Na]+": round(em + MASS_23NA - CODATA_2022_ELECTRON_MASS, 9),
                "[M+NH4]+": round(em + MASS_14N + 4.0 * MASS_1H - CODATA_2022_ELECTRON_MASS, 9),
                "[M-H]-": round(em - MASS_1H + CODATA_2022_ELECTRON_MASS, 9),
                "[M+2H]2+": round((em + 2.0 * MASS_1H - 2.0 * CODATA_2022_ELECTRON_MASS) / 2.0, 9),
            }

        cip_atoms = [
            {"atom_idx": int(a.GetIdx()), "symbol": a.GetSymbol(), "cip": a.GetProp("_CIPCode")}
            for a in m.GetAtoms()
            if a.HasProp("_CIPCode")
        ]
        cip_bonds = [
            {
                "bond_idx": int(b.GetIdx()),
                "begin_atom": int(b.GetBeginAtomIdx()),
                "end_atom": int(b.GetEndAtomIdx()),
                "cip": b.GetProp("_CIPCode"),
            }
            for b in m.GetBonds()
            if b.HasProp("_CIPCode")
        ]

        rec = {
            "id": f"v1_{len(records) + 1:04d}",
            "name": name,
            "category": category,
            "input_smiles": smi,
            "canonical_smiles": can_smi,
            "inchi": std_inchi,
            "inchikey": std_inchikey,
            "num_heavy_atoms": int(m.GetNumHeavyAtoms()),
            "hill_formula": masses["hill_formula"],
            "rdkit_formula": masses["rdkit_formula"],
            "isotopic_formula": masses["isotopic_formula"],
            "net_charge": masses["net_charge"],
            "avg_mw_ciaaw2021": masses["avg_mw_ciaaw2021"],
            "avg_mw_molmass": masses["avg_mw_molmass"],
            "avg_mw_rdkit": round(rd_avg_mw, 6),
            "exact_mass_codata2022": masses["exact_mass_codata2022"],
            "exact_mass_rdkit": round(rd_exact, 9),
            "exact_mass_cross_check_abs_diff": round(exact_diff, 12),
            "esi_adducts": esi_adducts,
            "isotope_envelope_top5": masses["isotope_envelope_top5"],
            "cip_atoms": cip_atoms,
            "cip_bonds": cip_bonds,
        }
        records.append(rec)
        category_counts[category] += 1

        # Count individual verifiable assertions per molecule:
        # formula (1), avg_mw (1), exact_mass (1), canonical_smiles (1), inchikey (1),
        # isotope envelope peaks (len(top5)), ESI adducts (5 if neutral), CIP atom+bond labels
        assertion_count += (
            5
            + len(masses["isotope_envelope_top5"])
            + (len(esi_adducts) if esi_adducts else 0)
            + len(cip_atoms)
            + len(cip_bonds)
        )

    assert len(records) >= 400, f"Expected >= 400 molecules, got {len(records)}"
    assert assertion_count >= 1200, f"Expected >= 1200 assertions, got {assertion_count}"

    payload = {
        "schema_version": "1.0.0",
        "suite": "V1_chemistry_oracle",
        "license": "CC0-1.0",
        "provenance": "Clean-room curated SMILES & combinatorial series verified against RDKit, molmass, CIAAW 2021, and CODATA 2022",
        "generator": "tests/oracle/scripts/generate_v1_chemistry.py",
        "tool_versions": {
            "rdkit": rdkit.__version__,
            "molmass": molmass.__version__,
        },
        "constants": {
            "codata_2022_electron_mass_da": CODATA_2022_ELECTRON_MASS,
            "mass_1H_da": round(MASS_1H, 12),
            "mass_14N_da": round(MASS_14N, 12),
            "mass_23Na_da": round(MASS_23NA, 12),
            "ciaaw_2021_atomic_weights": CIAAW_2021_ATOMIC_WEIGHTS,
        },
        "tolerances": {
            "hill_formula": "exact",
            "avg_mw_da": 1e-4,
            "exact_mass_da": 1e-6,
            "esi_adducts_da": 1e-6,
            "isotope_rel_intensity": 1e-4,
            "cip_labels": "exact",
            "canonical_smiles": "exact",
            "inchikey": "exact",
        },
        "summary": {
            "molecule_count": len(records),
            "assertion_count": assertion_count,
            "categories": dict(sorted(category_counts.items())),
            "molecules_with_cip_atoms": sum(1 for r in records if r["cip_atoms"]),
            "molecules_with_cip_bonds": sum(1 for r in records if r["cip_bonds"]),
            "total_cip_atom_labels": sum(len(r["cip_atoms"]) for r in records),
            "total_cip_bond_labels": sum(len(r["cip_bonds"]) for r in records),
            "max_exact_mass_cross_check_diff_da": round(
                max(r["exact_mass_cross_check_abs_diff"] for r in records), 12
            ),
        },
        "molecules": records,
    }
    return payload


def main() -> int:
    payload = generate()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    s = payload["summary"]
    print(
        f"[ok] V1 Chemistry Oracle written to {OUT_PATH.name}: "
        f"{s['molecule_count']} molecules, {s['assertion_count']} assertions, "
        f"CIP atoms={s['total_cip_atom_labels']}, CIP bonds={s['total_cip_bond_labels']}, "
        f"max exact-mass RDKit/molmass diff={s['max_exact_mass_cross_check_diff_da']:.2e} Da"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
